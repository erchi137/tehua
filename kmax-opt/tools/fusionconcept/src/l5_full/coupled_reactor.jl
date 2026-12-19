"""Volumes of the actual nested emission meshes, without analytic-volume rescaling."""
function reactor_source_volumes(assembly)
    N=Neutronics
    N.transport_geometry_digest(assembly.geometry)==assembly.geometry_sha256 ||
        throw(ArgumentError("reactor assembly digest does not match its current geometry"))
    volumes=[assembly.geometry.solids[r.outer].volume_m3-
        (r.inner==0 ? 0. : assembly.geometry.solids[r.inner].volume_m3) for r in assembly.source_shells]
    !isempty(volumes) && all(x->isfinite(x)&&x>0,volumes) ||
        throw(ArgumentError("positive nested source volumes required"))
    volumes
end

"""Bind the existing uniform burn model to the actual emitting mesh volumes.

The source energy preserves the measured neutron power exactly. It is the
window's mean neutron energy, not a resolved Doppler/reaction-product spectrum.
Spatially uniform emissivity is the existing lumped burn model's assumption.
"""
function burn_neutron_sources(assembly,window;volume_m3)
    volumes=reactor_source_volumes(assembly)
    isapprox(sum(volumes),volume_m3;rtol=1e-12,atol=0) ||
        throw(DomainError((sum(volumes),volume_m3),"burn and neutron source volumes disagree"))
    rates=window.source_rate_s.*(volumes/sum(volumes))
    energy=window.mean_neutron_energy_eV
    isapprox(sum(rates)*energy*FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C,
        window.neutron_power_W;rtol=1e-12,atol=0) || error("burn-to-neutron power transfer failed")
    sources=[Neutronics.VolumeNeutronSource(assembly.geometry,[r],reshape([rate],1,1),[energy])
        for (r,rate) in zip(assembly.source_shells,rates)]
    (;sources,rates_s=rates,volumes_m3=volumes,mean_neutron_energy_eV=energy,
        neutron_power_W=window.neutron_power_W,spectrum_resolved=false,
        emissivity_model="uniform in the actual emitting volume of the lumped burn solve")
end

"""Transfer declared outgoing burn heat ports to actual thermal boundary faces.

Target heat uses the upstream SOL footprint check. Other ports use an
explicit uniform-on-selected-faces approximation and retain that limitation.
No unassigned photon/particle loss is silently converted to recovered heat.
"""
function reactor_surface_heat(window,grid,target_faces,wall_power_ports)
    by_face=Dict(burn_target_surface_fluxes(window,grid,target_faces))
    transfers=Dict("target_heat"=>window.target_heat_W)
    for (name,faces) in wall_power_ports
        name!="target_heat" && name!="escaping_neutrons" && haskey(window.signed_boundary_powers_W,name) ||
            throw(ArgumentError("unknown or duplicate wall-power port"))
        power=-window.signed_boundary_powers_W[name]
        power>=0 && !isempty(faces) || throw(ArgumentError("wall recovery requires an outgoing heat port and actual faces"))
        patches=if first(faces) isa Pair
            faces
        else
            all(i->1<=i<=length(grid.boundary),faces) || throw(ArgumentError("wall heat face is outside the thermal grid"))
            [i=>grid.boundary[i].area_m2 for i in faces]
        end
        area=sum(last,patches)
        target_footprint_areas(grid,patches,area)
        for (i,weight) in patches
            by_face[i]=get(by_face,i,0.)+power*weight/(area*grid.boundary[i].area_m2)
        end
        transfers[name]=power
    end
    fluxes=[(i,by_face[i]) for i in sort!(collect(keys(by_face)))]
    (;fluxes,transferred_powers_W=transfers,
        footprint_scope="uniform physical SOL footprint transferred by patch area; other declared ports uniform on selected faces")
end

const PHYSICAL_RECEIVER_TAG = 4
const CONTIGUOUS_RECEIVER_TAG = 5
const HEAT_RELOCATION_INDEX_RINGS = 3

function physical_heat_receivers(grid,cell_regions)
    origin=first.(grid.edges_m)
    # Match the maximum possible physical displacement of the original ring
    # search, even when small duct cells crowd the intervening index positions.
    radius=(HEAT_RELOCATION_INDEX_RINGS+.5)*norm(map(axis->maximum(diff(axis)),grid.edges_m))
    block(point)=ntuple(a->floor(Int,(point[a]-origin[a])/radius),3)
    bins=Dict{NTuple{4,Int},Vector{Int}}()
    for (cell,region) in enumerate(cell_regions)
        key=(region,block(view(grid.centres_m,:,cell))...)
        push!(get!(Vector{Int},bins,key),cell)
    end
    function nearest(point,region)
        x,y,z=block(point)
        best=0;best_distance=radius^2
        for k in z-1:z+1,j in y-1:y+1,i in x-1:x+1
            for cell in get(bins,(region,i,j,k),())
                distance=sum(a->abs2(grid.centres_m[a,cell]-point[a]),1:3)
                if distance<best_distance
                    best=cell;best_distance=distance
                end
            end
        end
        best
    end
    (;nearest,radius_m=radius)
end

"""Tag heat by both transport material and the receiving warm or cold cell."""
function reactor_heat_voxels(assembly,grid;cell_regions=nothing,reference_projection=false)
    N=Neutronics;P=Plant
    grid=P.shared_thermal_grid(grid)
    n=length(grid.volumes_m3)
    cell_count=n+length(assembly.winding_regions)
    region_count=length(assembly.region_roles)
    relocated_tag_offset=cell_regions===nothing ? 0 : region_count*cell_count
    if cell_regions!==nothing
        length(cell_regions)==n && all(r->1<=r<=region_count && r ∉ assembly.winding_regions,cell_regions) ||
            throw(ArgumentError("warm thermal cells need their physical transport region identities"))
    end
    contiguous=Dict{Int,Vector{Int}}()
    if reference_projection
        # A layer cut by the Cartesian grid may lack a nearby centre. Only
        # identical, touching warm solids can share a receiver. Keep the
        # original irradiation region in the score and audit this projection.
        for (a,b) in zip(assembly.layer_records[1:end-1],assembly.layer_records[2:end])
            a.region>0 && b.region>0 && a.outer==b.inner && a.material==b.material || continue
            push!(get!(Vector{Int},contiguous,a.region),b.region)
            push!(get!(Vector{Int},contiguous,b.region),a.region)
        end
    end
    function make_receiver(part,regions,offset)
        physical=regions===nothing ? nothing : physical_heat_receivers(part,regions)
        function locate(point,region)
            cell=P.thermal_cell_index(part,point)
            regions===nothing && return cell>0 ? offset+cell : 0
            cell>0 && regions[cell]==region && return offset+cell
            all(a->first(part.edges_m[a])<=point[a]<=last(part.edges_m[a]),1:3) || return 0
            # Track a cut-cell deposit at a nearby centre of the same scored material.
            ijk=ntuple(3) do axis
                edges=part.edges_m[axis]
                clamp(searchsortedlast(edges,point[axis]),1,part.shape[axis])
            end
            for ring in 1:HEAT_RELOCATION_INDEX_RINGS
                range_for(a)=max(1,ijk[a]-ring):min(part.shape[a],ijk[a]+ring)
                best=0;distance=Inf
                for k in range_for(3),j in range_for(2),i in range_for(1)
                    neighbour=part.cell_index[i,j,k]
                    neighbour>0 && regions[neighbour]==region || continue
                    d=sum((part.centres_m[a,neighbour]-point[a])^2 for a in 1:3)
                    if d<distance
                        best=neighbour;distance=d
                    end
                end
                best>0 && return ring*relocated_tag_offset+offset+best
            end
            # Fine duct interfaces can crowd index rows without changing distance.
            receiver=physical.nearest(point,region)
            receiver>0 && return PHYSICAL_RECEIVER_TAG*relocated_tag_offset+offset+receiver
            best=0;distance=Inf
            for neighbour in get(contiguous,region,Int[])
                candidate=physical.nearest(point,neighbour)
                candidate>0 || continue
                d=sum(a->abs2(part.centres_m[a,candidate]-point[a]),1:3)
                if d<distance
                    best=candidate;distance=d
                end
            end
            best>0 ? CONTIGUOUS_RECEIVER_TAG*relocated_tag_offset+offset+best : 0
        end
        (;locate,radius=physical===nothing ? 0. : physical.radius_m)
    end
    if grid isa P.PartitionedThermalGrid
        cell_regions===nothing && throw(ArgumentError("partitioned deposition requires physical region ownership"))
        owners=zeros(Int,region_count)
        receivers=map(eachindex(grid.parts)) do i
            regions=view(cell_regions,P.thermal_part_cells(grid,i))
            for region in unique(regions)
                owners[region]==0 || throw(ArgumentError("a thermal region crosses isolated parts"))
                owners[region]=i
            end
            make_receiver(grid.parts[i],regions,grid.cell_offsets[i])
        end
    else
        owners=ones(Int,region_count)
        receivers=[make_receiver(grid,cell_regions,0)]
    end
    function tagged(point,region=N.material_region(assembly.geometry,point))
        region>0 || return 0
        offset=(region-1)*cell_count
        winding=findfirst(==(region),assembly.winding_regions)
        winding===nothing || return offset+n+winding
        owner=owners[region]
        owner>0 || return 0
        receiver=receivers[owner].locate(point,region)
        receiver>0 ? offset+receiver : 0
    end
    (;voxel_index=tagged,cell_count,relocated_tag_offset,
        physical_receiver_radius_m=maximum(r->r.radius,receivers))
end

"""Apply the Benchmark I bounded regional estimator to the shared thermal mesh.

Heat tallies retain their original regional label even where a thermal cell
straddles a material boundary. For inclusive Q, only regional covariance is
available. Preserve each region's measured within-region deposition shape
while transferring its conditioned power, and retain a correlated envelope.
"""
function bounded_reactor_transport(raw,materials,inventory,cell_count;aggregate_reactions=Dict(),relocated_tag_offset=0)
    N=Neutronics
    evidence=N.transport_reaction_evidence([raw],materials;initial_nuclear_mass_energy_J=[inventory],
        aggregate_reactions,bounded_inclusive=true)
    result=N.conservation_conditioned_transport(raw;maximum_raw_z=N.BENCHMARK_I_RAW_ENERGY_Z_LIMIT,reaction_evidence=evidence)
    before=vec(sum(raw.regional_mean[1:2,:];dims=1))
    after=vec(sum(result.regional_mean[1:2,:];dims=1))
    totals=zeros(length(before));heat=Dict{Int,Float64}();band=Dict{Int,Float64}()
    relocated=0.;physical_heat=0.;contiguous_heat=0.;largest_ring=0
    for (tag,value) in raw.voxel_heat_eV_per_source
        tag>0 || throw(ArgumentError("unmapped neutron heat cannot supply the reactor thermal mesh"))
        ring=relocated_tag_offset>0 ? fld(tag-1,relocated_tag_offset) : 0
        canonical=tag-ring*relocated_tag_offset
        region=fld(canonical-1,cell_count)+1;cell=mod1(canonical,cell_count)
        standard_error=raw.voxel_heat_standard_error_eV[tag]
        if iszero(before[region]) && iszero(after[region]) && iszero(value) && iszero(standard_error)
            continue
        end
        before[region]>0 || throw(DomainError((;region,cell,ring,cell_heat_eV=value,cell_standard_error_eV=standard_error,
            regional_heat_eV=before[region],conditioned_regional_heat_eV=after[region]),
            "source tile has heat or uncertainty without a positive regional tally"))
        totals[region]+=value
        fraction=value/before[region]
        ratio=after[region]/before[region]
        if ring>0
            relocated+=value*ratio
            if ring==PHYSICAL_RECEIVER_TAG
                physical_heat+=value*ratio
            elseif ring==CONTIGUOUS_RECEIVER_TAG
                contiguous_heat+=value*ratio
            else
                largest_ring=max(largest_ring,ring)
            end
        end
        heat[cell]=get(heat,cell,0.)+value*ratio
        # This L1 envelope includes the regional adjustment as a systematic term.
        band[cell]=get(band,cell,0.)+3ratio*standard_error+fraction*abs(after[region]-before[region])
    end
    missing=findfirst(i->!isapprox(totals[i],before[i];rtol=1e-12,atol=0),eachindex(before))
    missing===nothing || throw(DomainError((;region=missing,tiled_eV=totals[missing],regional_eV=before[missing]),
        "thermal tiles do not cover all recorded regional heat"))
    isapprox(sum(values(heat)),sum(result.mean[3:4]);rtol=1e-12,atol=0) ||
        throw(ArgumentError("conditioned regional power was not conserved during thermal transfer"))
    limits=vcat(result.limitations,["bounded regional covariance; conditional heat redistributed in the measured within-region proportions",
        "correlated cell bands use an L1 envelope; no inclusive joint spatial covariance"])
    largest_ring>0 && push!(limits,"some cut-cell heat uses an adjacent centre of the same transport material")
    physical_heat>0 && push!(limits,"additional cut-cell heat uses the nearest same-region centre within the recorded coarse-grid distance bound")
    contiguous_heat>0 && push!(limits,"reference-only cut-cell heat projects to a nearby cell in an identical contiguous solid; original irradiation region retained")
    merge(result,(;voxel_heat_eV_per_source=heat,voxel_heat_standard_error_eV=Dict(k=>v/3 for (k,v) in band),
        relocated_heat_eV_per_source=relocated,largest_heat_relocation_ring=largest_ring,
        physical_receiver_heat_eV_per_source=physical_heat,contiguous_receiver_heat_eV_per_source=contiguous_heat,
        spatial_heat_conditioned=true,bounded_nuclear_Q=true,limitations=limits))
end

function quasi_stationary_burn_evidence(window)
    drift=window.window_port_drift_W
    balance_ports=("nuclear_release_and_transmutation","auxiliary_heating","target_heat","fast_alpha_wall")
    all(p->haskey(drift,p),balance_ports) && window.window_throughput_W>0 || return nothing
    all(isfinite,values(drift)) && window.balance.independent_balance<1e-6 &&
        iszero(window.balance.numerical_floor_injection_J) || return nothing
    relative=maximum(p -> drift[p]/max(abs(window.signed_boundary_powers_W[p]),1e-6window.window_throughput_W),balance_ports)
    relative_storage=window.stored_energy_drift_W/window.window_throughput_W
    max(relative,relative_storage)<=.1 || return nothing
    Dict("status"=>"within_tolerance","relative_defect"=>window.balance.independent_balance,
        "operating_regime"=>"quasi_stationary_burn_window","scope"=>"mean electrical plant ports of the measured finite burn window",
        "window_duration_s"=>window.duration_s,
        "relative_power_drift"=>relative,"relative_storage_drift"=>relative_storage,
        "port_drift_W"=>drift,"stored_energy_drift_W"=>window.stored_energy_drift_W)
end

"""Use the actual signed burn window to set auxiliary work and fuel throughput."""
function reactor_burn_plant_source(window)
    auxiliary=window.signed_boundary_powers_W["auxiliary_heating"]
    auxiliary>=0 || throw(DomainError(auxiliary,"negative auxiliary work needs a cooling actuator model"))
    fuel_feed=sum(window.signed_boundary_powers_W[k] for k in ("quasineutral_fuel","edge_neutral_gas"))
    fuel_feed>=0 || throw(DomainError(fuel_feed,"negative fuel-feed work needs a recovery model"))
    injected_T=window.signed_particle_ports_s["quasineutral_fuel"][2]+
        window.signed_particle_ports_s["edge_neutral_gas"][2]
    burn_fraction=window.source_rate_s/injected_T
    0<burn_fraction<=1 ||
        throw(DomainError(burn_fraction,"constant-duty fuel model cannot represent burn exceeding current tritium feed"))
    (;auxiliary_deposited_W=auxiliary,fuel_feed_enthalpy_W=fuel_feed,injected_tritium_atoms_s=injected_T,burn_fraction)
end

function reactor_refinement_observations(plant,window;geometry_sha256=nothing)
    observation=(;coolant_heat_W=plant.thermal.outlet_enthalpy_rise_W, gross_W=plant.power.gross_electric_W,
        recirculating_W=plant.power.recirculating_electric_W, target_heat_W=window.target_heat_W,
        neutron_power_W=window.neutron_power_W,fusion_power_W=window.fusion_power_W)
    geometry_sha256===nothing && return observation
    merge(observation,(;geometry_sha256,winding_loads=[(;
        support_stress_Pa=w.support_peak_von_mises_Pa,elastic_strain=w.winding_elastic_strain_peak)
        for w in plant.windings]))
end

function reactor_wall_stress_evidence(wall,assembly,cell_regions)
    function label(state)
        cell_regions===nothing && return state
        region=cell_regions[state.thermal_cell]
        merge(state,(;region=assembly.geometry.regions[region].name,role=string(assembly.region_roles[region])))
    end
    if hasproperty(wall,:observations)
        (;peak,worst_yield)=wall.observations
        free_equilibrium_relative_defect=wall.free_equilibrium_relative_defect
    else
        peak=Plant.wall_point_observation(wall,wall.stress.peak_point)
        worst_yield=Plant.wall_point_observation(wall,wall.stress.worst_margin_point)
        free_equilibrium_relative_defect=wall.solution.relative_equilibrium_residual
    end
    (;geometry_sha256=assembly.geometry_sha256,peak=label(peak),worst_yield=label(worst_yield),
        free_equilibrium_relative_defect,net_force_relative_defect=wall.net_force_relative_defect)
end

function reactor_winding_refinement(plant,reference,geometry_sha256)
    reference===nothing && return nothing
    prior=get(reference,:winding_loads,nothing)
    prior===nothing && return nothing
    reference.geometry_sha256==geometry_sha256 && length(prior)==length(plant.windings) ||
        throw(ArgumentError("winding refinement observations use a different physical reactor"))
    [begin
        stress=w.support_peak_von_mises_Pa
        strain=w.winding_elastic_strain_peak
        stress_delta=abs(stress-coarse.support_stress_Pa)
        strain_delta=abs(strain-coarse.elastic_strain)
        support_index=findfirst(==(:support),w.sweep.region)
        (;support_stress_Pa=stress,support_stress_grid_delta_Pa=stress_delta,support_stress_upper_Pa=stress+stress_delta,
            support_limit_Pa=w.materials[support_index].yield_Pa,elastic_strain=strain,elastic_strain_grid_delta=strain_delta,
            elastic_strain_upper=strain+strain_delta,elastic_strain_limit=strain+w.strain_margin,
            net_force_relative_defect=w.net_force_relative_defect)
    end for (w,coarse) in zip(plant.windings,prior)]
end

function reactor_plant_gain_bound(plant,window,transports,rates,parameters,services,window_evidence,reference,dec;
    external_hydraulic_allowance_W=0.,recovered_heat_ports=("target_heat",),kinetic_allowance=nothing)
    (window_evidence===nothing || reference===nothing) && return nothing
    e=FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
    nuclear_band=sum(rate*e*(3sum(r.standard_error[3:4])+r.evaluation_kerma_bound_eV+r.aggregate_MT5_Q_bound_eV)
        for (r,rate) in zip(transports,rates))
    observed=reactor_refinement_observations(plant,window)
    refinement_heat=abs(observed.coolant_heat_W-reference.coolant_heat_W)+
        abs(observed.target_heat_W-reference.target_heat_W)+abs(observed.neutron_power_W-reference.neutron_power_W)
    drift=window_evidence["port_drift_W"]
    all(port->haskey(drift,port),recovered_heat_ports) ||
        throw(ArgumentError("recovered wall heat requires a same-window drift measurement"))
    wall_heat_band=sum(drift[port] for port in recovered_heat_ports;init=0.)
    deposition_W=sum(rate*e*sum(r.mean[3:4]) for (r,rate) in zip(transports,rates))
    neutron_heat_band=drift["escaping_neutrons"]*deposition_W/window.neutron_power_W
    window_heat=wall_heat_band+neutron_heat_band+drift["nuclear_release_and_transmutation"]+
        window_evidence["stored_energy_drift_W"]
    kinetic_heat=kinetic_allowance===nothing ? 0. : kinetic_allowance.conductive_W
    kinetic_advected=kinetic_allowance===nothing ? 0. : kinetic_allowance.particle_enthalpy_W
    kinetic_relative=kinetic_allowance===nothing ? 0. : kinetic_allowance.relative_allowance
    heat_band=nuclear_band+window_heat+refinement_heat+kinetic_heat+kinetic_advected
    gross_grid=abs(observed.gross_W-reference.gross_W)
    gross_low=0.;gross_high=0.
    for (stream,measurement) in zip(parameters.primary_streams,plant.stream_measurements)
        nominal=measurement.heat_W
        capacity=nominal/(measurement.outlet_K-measurement.inlet_K)
        lower=max(0.,nominal-heat_band)
        adverse_outlet=measurement.inlet_K+lower/capacity
        if adverse_outlet>measurement.inlet_K
            cycle=Plant.co2_brayton_cycle(;heat_input_W=lower,source_hot_K=adverse_outlet,
                source_return_K=measurement.inlet_K,stream.cycle_parameters...)
            cycle.feasible && (gross_low+=cycle.gross_electric_W)
        end
        gross_high+=nominal+heat_band
    end
    gross_low=max(0.,gross_low-gross_grid)
    gross_high+=gross_grid+(dec===nothing ? 0. : last(dec.gross_electric_interval_W)+drift["fast_alpha_wall"])
    recirc_grid=abs(observed.recirculating_W-reference.recirculating_W)
    cold_factor=(services.ambient_temperature_K/services.cold_temperature_K-1)/services.cryogenic_second_law_efficiency
    fuel_feed=reactor_burn_plant_source(window).fuel_feed_enthalpy_W
    fuel_heater_band=fuel_feed>0 ?
        (drift["quasineutral_fuel"]+drift["edge_neutral_gas"])/services.fuel_feed_heater_efficiency : 0.
    pipe_band=external_hydraulic_allowance_W/services.pump_efficiency
    kinetic_electric=kinetic_allowance===nothing ? 0. : kinetic_heat/services.wall_plug_efficiency+
        kinetic_advected/min(services.wall_plug_efficiency,services.fuel_feed_heater_efficiency)
    recirc_band=recirc_grid+drift["auxiliary_heating"]/services.wall_plug_efficiency+cold_factor*nuclear_band+
        fuel_heater_band+pipe_band+kinetic_electric
    recirc_upper=observed.recirculating_W+recirc_band
    recirc_upper>0 || throw(ArgumentError("engineering gain requires positive plant recirculation"))
    uncertainty=max(heat_band/max(observed.coolant_heat_W,floatmin()),recirc_band/recirc_upper,
        window_evidence["relative_power_drift"],kinetic_relative)
    (;Q_eng_lower=(gross_low-recirc_upper)/recirc_upper,gross_electric_interval_W=(gross_low,gross_high),
        recirculating_upper_W=recirc_upper,nuclear_heat_band_W=nuclear_band,burn_window_heat_band_W=window_heat,
        wall_recovery_drift_band_W=wall_heat_band,neutron_source_drift_band_W=neutron_heat_band,
        refinement_heat_band_W=refinement_heat,refinement_gross_band_W=gross_grid,
        refinement_recirc_band_W=recirc_grid,burn_window_fuel_heater_band_W=fuel_heater_band,
        external_pipe_electric_band_W=pipe_band,kinetic_conductive_band_W=kinetic_heat,
        kinetic_particle_enthalpy_band_W=kinetic_advected,kinetic_electric_band_W=kinetic_electric,
        kinetic_total_flux_relative_band=kinetic_relative,
        maximum_model_uncertainty=uncertainty)
end

function reactor_kinetic_allowance(bound,support)
    bound===nothing && return nothing
    area=support.area
    particle_s=area*sum(bound.particle_m2_s.allowance)
    # Use the largest resolved thermal energy for every uncertain particle,
    # including electrons. The measured nominal burn retains its own ports.
    particle_enthalpy_W=particle_s*last(support.g.energy)*Edge.keV_J
    (;conductive_W=area*sum(bound.conductive_W_m2.allowance),particle_s,particle_enthalpy_W,
        bound.relative_allowance)
end

function reactor_external_target_pipes(assembly,channels,piping)
    groups=piping.channel_indices_by_port
    length(groups)==2 && all(!isempty,groups) || throw(ArgumentError("two physical target channel banks required"))
    indices=vcat(collect.(groups)...)
    allunique(indices) && all(i->i isa Integer && !(i isa Bool) && 1<=i<=length(channels),indices) ||
        throw(ArgumentError("target pipe banks need distinct physical coolant channels"))
    ports=[Dict("z_m"=>patch.z_m) for patch in open_bore_footprint(assembly).patches]
    # Require the declared channels to lie at the matching end of the machine.
    for (port,group) in zip(ports,groups)
        for i in group
            all(s->sign(port["z_m"])*s.middle_m[3]>0,channels[i].segments) ||
                throw(ArgumentError("target pipe bank includes a channel on the other end"))
        end
    end
    mass=[sum(channels[i].mass_flow_kg_s for i in group) for group in groups]
    banks=open_target_external_pipes(shared_reactor_field(assembly),assembly,ports,mass;piping.parameters...)
    nominal=sum(b.supply.nominal_hydraulic_W+b.return_pipe.nominal_hydraulic_W for b in banks)
    allowance=sum(b.supply.magnetic_allowance_W+b.return_pipe.magnetic_allowance_W for b in banks)
    (;banks,nominal_hydraulic_W=nominal,magnetic_allowance_W=allowance)
end

function reactor_burn_neutron_declaration(mapping,window;irradiation_time_s=get(mapping.declaration,"irradiation_time_s",nothing))
    FusionConceptStage01._neutron_source_energy_matches(get(mapping.row,"source_neutron_energy_eV",nothing),
        window.mean_neutron_energy_eV) ||
        throw(ArgumentError("mainline neutron response differs from the coupled burn source"))
    config=deepcopy(mapping.declaration)
    config["dt_finite_burn_source"]=Dict("mean_neutron_energy_eV"=>window.mean_neutron_energy_eV,
        "source_rate_s"=>window.source_rate_s,"duration_s"=>window.duration_s)
    if irradiation_time_s!==nothing
        irradiation_time_s isa Real && !(irradiation_time_s isa Bool) && isfinite(irradiation_time_s) &&
            irradiation_time_s>0 || throw(ArgumentError("mainline winding exposure must be a positive physical time"))
        config["irradiation_time_s"]=Float64(irradiation_time_s)
    end
    config
end

function mainline_burn_release_evidence(account,window,reference)
    native_J=account["release_terms"]["dt_reaction"]
    modeled_J=window.fusion_power_W*window.duration_s
    drift_J=window.window_port_drift_W["nuclear_release_and_transmutation"]*window.duration_s
    refinement_J=abs(window.fusion_power_W-reference.fusion_power_W)*window.duration_s
    balance_J=abs(account["balance_defect_J"])
    defect_J=abs(native_J-modeled_J)
    allowance_J=drift_J+refinement_J+balance_J
    Dict("native_DT_release_J"=>native_J,"coupled_DT_release_J"=>modeled_J,
        "absolute_difference_J"=>defect_J,"window_drift_allowance_J"=>drift_J,
        "refinement_allowance_J"=>refinement_J,"native_balance_defect_J"=>balance_J,
        "within_observed_allowances"=>0<native_J && defect_J<=allowance_J)
end

function reactor_topology_evidence(config,design,field,beta_feedback,limitations)
    g=config["geometry"]
    topology=Dict{String,Any}()
    field===nothing && return topology
    hasproperty(design,:assembly) || return topology
    if g["metric"]=="toroidal" && haskey(g,"toroidal_equilibrium") &&
            beta_feedback!==nothing && beta_feedback.converged && hasproperty(design,:axis_seed_RZ_m)
        try
            core=closed_finite_beta_core(design,field)
            if core["usable_at_declared_core_radius"]
                row=first(core["trials"])
                equilibrium=copy(g["toroidal_equilibrium"])
                equilibrium["l5_finite_beta_nested_surfaces"]=Dict("iota_profile"=>row["refined_iota"],
                    "radii_m"=>row["profile_radii_m"],"field_scope"=>field.scope,"status"=>"computed")
                topology["toroidal_equilibrium"]=equilibrium
            end
        catch err
            err isa Union{ArgumentError,DomainError} || rethrow()
            push!(limitations,"L5 nested-surface trace: "*sprint(showerror,err))
        end
    elseif g["metric"]=="cylindrical" && haskey(config,"sol_two_zone")
        a,L=g["radius_m"],g["length_m"]
        launches=[(r*a*cos(θ),r*a*sin(θ),0.) for r in (.25,.55) for θ in (0.,π/2)]
        try
            function traces(step)
                shared_wall_connections(design.assembly,launches;field,arc_limit_m=2L,
                    maximum_step_m=step,trace_end_apertures=true)
            end
            step=min(.02a,.025)
            coarse,fine=traces(step),traces(step/2)
            hits(rows)=[p for r in rows for p in (r.forward,r.backward)]
            A,B=hits(coarse),hits(fine)
            resolved=all(p->p.status==:material_wall && abs(p.position_m[3])>=L/2,B)
            if resolved && all(x->x[1].status==x[2].status,zip(A,B))
                difference=maximum(abs(p.arc_m-q.arc_m) for (p,q) in zip(A,B))
                lengths=getproperty.(B,:arc_m)
                if difference<.01minimum(lengths)
                    topology["vacuum_open_connection"]=Dict("method"=>"l5_axial_wall_connections_v1",
                        "connection_length_m"=>sum(lengths)/length(lengths),
                        "sampled_length_range_m"=>collect(extrema(lengths)),
                        "maximum_refinement_difference_m"=>difference,"field_scope"=>field.scope)
                end
            end
        catch err
            err isa Union{ArgumentError,DomainError} || rethrow()
            push!(limitations,"L5 axial connection trace: "*sprint(showerror,err))
        end
    end
    topology
end

function reactor_mainline_hifi(declaration,assembly,mapping,window,plant,field,design,limitations;
        winding_refinement=nothing,beta_feedback=nothing,screening_review=false)
    F=FusionConceptStage01;E=Edge
    config=deepcopy(declaration.config)
    geometry=config["geometry"]
    coils=F.shell_curve_coils(geometry)
    F.winding_geometry_identity(F.canonical_winding.(coils))==
        F.winding_geometry_identity(F.canonical_winding.(assembly.mainline_coils)) ||
        throw(ArgumentError("mainline verification uses different physical coils"))
    irradiation_time_s=get(get(geometry,"neutron_transport",Dict()),"irradiation_time_s",
        get(mapping.declaration,"irradiation_time_s",nothing))
    irradiation_time_s!==nothing || throw(ArgumentError("physical winding irradiation time is required for the mainline HiFi assessment"))
    response=reactor_burn_neutron_declaration(mapping,window;irradiation_time_s)
    declared_neutronics=get(geometry,"neutron_transport",Dict())
    for key in ("end_aperture_radius_m","apertures")
        haskey(declared_neutronics,key) && (response[key]=declared_neutronics[key])
    end
    geometry["neutron_transport"]=response
    if haskey(config,"dt_fuel")
        fuel_data=get!(config,"dt_fuel",Dict{String,Any}())
        fuel_data["l5_measured_DT_fusion_power_W"]=window.fusion_power_W
        fuel_data["l5_measured_neutron_source_rate_s"]=window.source_rate_s
        fuel_data["l5_window_duration_s"]=window.duration_s
    end
    manifest_path=declaration.oracle_manifest_path
    manifest=declaration.oracle_manifest
    if !get(declaration,:synthetic_projection,false)
        all(k->haskey(config,k),("case","plasma","run","transport","plant")) ||
            throw(ArgumentError("live mainline verification needs a complete shell configuration"))
        initial_projection=get(declaration,:bind_burn_window,false) ?
            benchmark_k_bind_mainline_window!(config,window,design.mapping.shell_geometry) : nothing
        topology=reactor_topology_evidence(config,design,field,beta_feedback,limitations)
        haskey(topology,"toroidal_equilibrium") && (geometry["toroidal_equilibrium"]=topology["toroidal_equilibrium"])
        haskey(topology,"vacuum_open_connection") &&
            (config["sol_two_zone"]["vacuum_open_connection"]=topology["vacuum_open_connection"])
        task=get(declaration,:task,F.ConceptTask(duration_s=window.duration_s,step_s=window.duration_s/10))
        model=F.plasma_concept(config,task)
        replay=mainline_finite_window_assessment(model,task)
        assessment=replay.assessment
        assessment===nothing && throw(ArgumentError(get(replay.snapshot,"reason","live mainline window is unresolved")))
        comparison=replay.snapshot["coupled_burn_source_comparison"]
        assessment_mode=screening_review ? "mainline_finite_window_review" : "mainline_live_solve"
        assessment["hifi_review"]=Dict{String,Any}("assessment_mode"=>assessment_mode,
            "mainline_l5_roundtrip_passed"=>comparison["passed"],
            "l5_full_all_physics_pillars_closed"=>manifest["l5_full_all_physics_pillars_closed"])
        if F.compute_verified_net_gain(true,assessment["capabilities"],assessment["hifi_review"])
            scoped=F.assess_plasma_concept(model,task)
            assessment["model_scope_net_gain"]=scoped["model_scope_net_gain"]
        end
        assessment["full_physics_verified_net_gain"]=F.compute_expected_manifest_net_gain(assessment)
        bundle=F.export_hifi_verification_bundle(model.config,assessment)
        bundle["assessment_mode"]=assessment_mode
        bundle["coupled_burn_source_comparison"]=comparison
        bundle["mainline_finite_window"]=replay.snapshot
        initial_projection===nothing || (bundle["mainline_finite_window"]["initial_state_projection"]=initial_projection)
        if beta_feedback!==nothing
            bundle["equilibrium"]["finite_beta_equilibrium_feedback_converged"]=beta_feedback.converged
            bundle["equilibrium"]["beta_residual"]=isfinite(beta_feedback.beta_residual) ? beta_feedback.beta_residual : "unknown"
        end
        bind_l5_full_review!(bundle,manifest,manifest_path)
        return (;bundle,config=model.config,assessment,topology_evidence=topology)
    end
    state=Dict{String,Any}("field_scope"=>field.scope,
        "finite_beta_equilibrium_feedback_converged"=>beta_feedback!==nothing && beta_feedback.converged)
    if geometry["metric"]=="toroidal"
        topology=closed_finite_beta_core(design,field)
        topology["usable_at_declared_core_radius"] || throw(ArgumentError("finite-beta nested contours do not cover the declared closed core"))
        measured=first(topology["trials"])
        state["iota_profile"]=measured["refined_iota"]
        state["iota_profile_radii_m"]=measured["profile_radii_m"]
        state["finite_beta_contours"]=measured["poincare_contours"]
    end
    support=window.terminal_inventory_moments
    densities=support["density_m3"]
    energy=support["kinetic_energy_J_m3"]
    electron_keV=2energy[4]/(3densities[4]*E.keV_J)
    ion_keV=2sum(energy[i] for i in (1,2,3,5,6,7))/(3sum(densities[i] for i in (1,2,3,5,6,7))*E.keV_J)
    profiles=Dict("sampling_scope"=>"L5 volume-averaged terminal kinetic moments", "volume_m3"=>support["volume_m3"],
        "pressure_Pa"=>[2sum(energy)/3],"electron_density_m3"=>[densities[4]])
    support_limit=argmin(w->w.support_yield_margin,plant.windings)
    winding_limit=argmin(w->w.strain_margin/(w.winding_elastic_strain_peak+w.strain_margin),plant.windings)
    stress=support_limit.support_peak_von_mises_Pa
    yield_limit=stress*(1+support_limit.support_yield_margin)
    strain=winding_limit.winding_elastic_strain_peak
    strain_limit=strain+winding_limit.strain_margin
    if winding_refinement!==nothing
        stress_row=argmax(w->w.support_stress_upper_Pa/w.support_limit_Pa,winding_refinement)
        strain_row=argmax(w->w.elastic_strain_upper/w.elastic_strain_limit,winding_refinement)
        stress=stress_row.support_stress_upper_Pa;yield_limit=stress_row.support_limit_Pa
        strain=strain_row.elastic_strain_upper;strain_limit=strain_row.elastic_strain_limit
    end
    constraints=Dict("magnet_support_von_mises_Pa"=>Dict("threshold"=>yield_limit,"worst_value"=>stress,"margin"=>yield_limit-stress),
        "magnet_winding_elastic_strain"=>Dict("threshold"=>strain_limit,"worst_value"=>strain,"margin"=>strain_limit-strain))
    sol=Dict("peak_heat_flux_W_m2"=>window.target_heat_flux_W_m2,"exhaust_power_W"=>window.target_heat_W,
        "target_temperature_eV"=>window.final_edge.target_eV,"target_area_m2"=>window.target_area_m2,
        "target_footprint"=>window.target_footprint)
    row=Dict("status"=>"computed","magnetic"=>[state],"equilibrium_inputs"=>profiles,"sol"=>sol,
        "temperatures"=>Dict("electron_keV"=>[electron_keV],"ion_keV"=>[ion_keV]))
    gaps=unique(vcat(get(config["case"],"model_gaps",String[]),limitations,
        ["HiFi export carries solved L5 kinetic and engineering data; reduced mainline shell trajectories use a different fidelity"]))
    assessment=Dict("id"=>config["case"]["id"],"task"=>["L5 quasi-stationary finite burn window",string(window.duration_s)],
        "support"=>[row],"constraints"=>constraints,"model_gaps"=>gaps)
    assessment["hifi_review"]=Dict("assessment_mode"=>"l5_synthetic_projection","mainline_l5_roundtrip_passed"=>false)
    bundle=F.export_hifi_verification_bundle(config,assessment)
    bundle["assessment_mode"]="l5_synthetic_projection"
    bind_l5_full_review!(bundle,manifest,manifest_path)
    hasproperty(declaration,:prior_shell_comparison) &&
        (bundle["coupled_burn_source_comparison"]=declaration.prior_shell_comparison)
    (;bundle,config,assessment)
end

function reactor_burn_window_inputs(burn,support,transport)
    window=burn.window
    impurities=get(burn,:terminal_impurities,nothing)
    if impurities!==nothing
        get(window,:initial_population,nothing)===nothing ||
            throw(ArgumentError("burn initial population is both declared and sampled from the terminal species"))
        initial_population=k_open_burn_population(support.g,transport.physical_species;impurities...)
        window=merge(window,(;initial_population))
    end
    start=get(burn,:measurement_start_s,nothing)
    if start!==nothing
        !hasproperty(window,:first_window_step) && isfinite(start) && 0<=start<window.duration ||
            throw(ArgumentError("declare one valid start for the measured burn window"))
        steps=ceil(Int,window.duration/support.dt)
        first_window_step=1+min(steps-1,round(Int,steps*(start/window.duration)))
        window=merge(window,(;first_window_step))
    end
    window
end

const fuel_applicability=GK.MHD3D.M.fuel_applicability

function reactor_trajectory_inputs(design,fidelity,fuel_spec)
    inputs=merge(design.mhd,get(fidelity,:mhd,NamedTuple()))
    if hasproperty(design,:hybrid)
        inputs=merge(inputs,design.hybrid,get(fidelity,:hybrid,NamedTuple()))
        H=GK.L5Hybrid
        collisions=get(inputs,:collisions,H.Collisions())
        inputs=merge(inputs,(;collisions=H.Collisions(collisions.slowing,collisions.scattering,fuel_spec)))
    end
    M=GK.MHD3D
    physics=inputs.physics
    merge(inputs,(;physics=M.TwoFluidPhysics(M.M.with_fuel(physics.transport,fuel_spec);
        hall=physics.hall,electron_pressure=physics.electron_pressure)))
end

function reactor_thermal_components(state,grid;thermal_weights=nothing)
    M=GK.MHD3D
    electron=ions=volume=0.0
    for index in CartesianIndices(grid.cells)
        i,j,k=Tuple(index)
        q=M.primitive_3d(state,grid,i,j,k,Val(false))
        v=thermal_weights===nothing ? grid.volume[i] : thermal_weights[index]
        electron+=v*q.ee;ions+=v*q.ei;volume+=v
    end
    (electron/volume,ions/volume)
end

function reactor_beta_feedback_step(initial,terminal,grid,window,previous;damping,rtol,thermal_weights=nothing)
    M=GK.MHD3D
    target=window.terminal_inventory_moments["kinetic_energy_J_m3"]
    desired=(target[4],sum(target[i] for i in (1,2,3,5,6,7)))
    actual=reactor_thermal_components(terminal,grid;thermal_weights)
    all(x->isfinite(x)&&x>0,(desired...,actual...)) ||
        throw(DomainError((desired,actual),"finite-beta feedback needs positive thermal densities"))
    pressure_residual=maximum(abs(a-b)/max(a,b) for (a,b) in zip(actual,desired))
    field_residual=if previous===nothing
        Inf
    else
        fields=M.M.face_arrays(terminal.field)
        old=M.M.face_arrays(previous.field)
        max(maximum(norm(a-b) for (a,b) in zip(fields,old)),0.0)/
            max(maximum(norm,fields),maximum(norm,old),floatmin(Float64))
    end
    beta_residual=max(pressure_residual,field_residual)
    updated=M.M.copy_state!(M.MHDState(grid),initial)
    e_scale=1+damping*(desired[1]/actual[1]-1)
    i_scale=1+damping*(desired[2]/actual[2]-1)
    for index in CartesianIndices(grid.cells)
        q=M.primitive_3d(initial,grid,Tuple(index)...,Val(false))
        fraction=thermal_weights===nothing ? 1.0 : thermal_weights[index]/grid.volume[index[1]]
        updated.ion_energy[index]=(thermal_weights===nothing ? i_scale : 1+fraction*(i_scale-1))*q.ei
        updated.energy[index]+=fraction*((e_scale-1)*q.ee+(i_scale-1)*q.ei)
    end
    (;updated,beta_residual,pressure_residual,field_residual,converged=beta_residual<=rtol)
end

function reactor_beta_feedback(coupled_window,mhd_inputs;max_iters,damping,rtol,thermal_weights=nothing,
        max_backtracks::Int=0,progress=(iteration,data)->nothing,on_backtrack=(data)->nothing)
    max_iters>=1 && 0<damping<=1 && 0<rtol<1 && max_backtracks>=0 ||
        throw(ArgumentError("invalid finite-beta feedback controls"))
    previous=nothing
    preceding_inputs=nothing
    preceding_window=nothing
    preceding_pressure=Inf
    used_damping=damping
    backtracks=0
    for iteration in 1:max_iters
        local result,terminal,update
        while true
            rejected=try
                result=coupled_window(mhd_inputs)
                terminal=result.hybrid===nothing ? result.mhd.final : result.hybrid.state
                update=reactor_beta_feedback_step(mhd_inputs.initial,terminal,mhd_inputs.grid,
                    result.window,previous;damping=used_damping,rtol,thermal_weights)
                if max_backtracks>0 && !update.converged && update.pressure_residual>preceding_pressure
                    backtracks<max_backtracks || throw(DomainError(
                        (preceding_pressure,update.pressure_residual),"finite-beta pressure backtracking exhausted"))
                    (;reason="pressure_residual_increased",preceding_pressure,trial_pressure=update.pressure_residual)
                else
                    nothing
                end
            catch err
                err isa DomainError && err.msg==KINETIC_BURN_INWARD_REASON &&
                    previous!==nothing && backtracks<max_backtracks || rethrow()
                (;reason="inward_kinetic_flux",failed_rates_s_inv=err.val)
            end
            rejected===nothing && break
            used_damping/=2
            backtracks+=1
            on_backtrack((;iteration,backtracks,damping=used_damping,rejected...))
            fallback=reactor_beta_feedback_step(preceding_inputs.initial,previous,preceding_inputs.grid,
                preceding_window,nothing;damping=used_damping,rtol,thermal_weights)
            mhd_inputs=merge(preceding_inputs,(;initial=fallback.updated))
        end
        progress(iteration,(;update.pressure_residual,update.field_residual,update.beta_residual,
            update.converged,damping=used_damping))
        if update.converged || iteration==max_iters
            return result,(;update.converged,update.beta_residual,update.pressure_residual,
                update.field_residual,iterations=iteration,backtracks)
        end
        previous=terminal
        preceding_inputs=mhd_inputs
        preceding_window=result.window
        preceding_pressure=update.pressure_residual
        mhd_inputs=merge(mhd_inputs,(;initial=update.updated))
    end
end

function reactor_coupled_burn(design,fidelity,fuel_spec;trace_end_apertures,progress,measured,
        finite_beta_feedback,max_beta_iters,beta_damping,beta_rtol,thermal_weights=nothing,max_beta_backtracks=0)
    F=FusionConceptStage01;N=Neutronics
    assembly=design.assembly
    volumes=reactor_source_volumes(assembly)
    closed_target=get(assembly,:closed_target,nothing)
    mapping_inputs=get(design,:mapping,nothing)
    controls=design.burn.controls
    base_burn_settings=merge(design.burn.support,get(fidelity,:burn,NamedTuple()))
    mhd_inputs=reactor_trajectory_inputs(design,fidelity,fuel_spec)
    case_evidence=get(design,:case_evidence,(stage,data)->nothing)
    settings(name,base)=merge(base,get(fidelity,name,NamedTuple()))
    function coupled_window(mhd_inputs)
        hybrid=nothing;mhd=nothing
        if hasproperty(design,:hybrid)
            hybrid=measured("MHD_fast_alpha_feedback") do
                shared_hybrid_trajectory(assembly;mhd_inputs...)
            end
        else
            mhd=measured("mhd") do
                shared_mhd_trajectory(assembly;mhd_inputs...)
            end
        end
        field=shared_reactor_field(assembly;mhd_run=mhd,hybrid_run=hybrid)
        kinetic_settings=settings(:kinetics,design.kinetics)
        terminal_control=get(kinetic_settings,:terminal_hybrid,nothing)
        terminal_input=nothing
        transport=measured("kinetic_transport") do
            if terminal_control===nothing
                return shared_kinetic_transport(assembly;field,kinetic_settings...)
            end
            hybrid!==nothing && mapping_inputs!==nothing ||
                throw(ArgumentError("terminal kinetic binding requires the candidate Hybrid and physical geometry"))
            terminal_input=benchmark_k_terminal_kinetic_inputs(design,hybrid,field,terminal_control;progress)
            numerical=(; (key=>value for (key,value) in pairs(kinetic_settings) if key != :terminal_hybrid)...)
            shared_kinetic_transport(assembly;field=terminal_input.field,merge(numerical,terminal_input.settings)...)
        end
        seed_source=N.VolumeNeutronSource(assembly.geometry,assembly.source_shells,
            reshape(volumes, :,1),[F.BENCHMARK_DT_NEUTRON_EV])
        orbit=measured("fast_alpha_orbits") do
            orbit_settings=merge(settings(:orbit,design.orbit),(;trace_end_apertures))
            orbit_field=thermal_weights===nothing || terminal_input===nothing ? field : terminal_input.field
            shared_geometry_orbit_support(assembly,seed_source;field=orbit_field,orbit_settings...)
        end
        burn_settings=base_burn_settings
        if terminal_input!==nothing && terminal_input.connection_length_m!==nothing
            burn_settings=merge(burn_settings,(;connection_length_m=terminal_input.connection_length_m))
        end
        closed_sol=nothing
        if closed_target!==nothing
            trace_card=get(design.burn,:closed_sol,nothing)
            trace_card!==nothing || throw(ArgumentError("toroidal limiter bays require declared SOL launch points"))
            trace_field=terminal_input===nothing ? field : terminal_input.field
            closed_sol=measured("closed_limiter_SOL_connections") do
                benchmark_k_closed_sol_connections(assembly,trace_field,trace_card)
            end
            burn_settings=merge(burn_settings,get(fidelity,:closed_burn,NamedTuple()),
                (;connection_length_m=closed_sol.connection_length_m))
        end
        support=kinetic_burn_support(transport,orbit;volume_m3=sum(volumes),merge(burn_settings,(;fuel=fuel_spec))...)
        window=measured("burn_SOL") do
            try
                burn_operating_window(support,controls;reactor_burn_window_inputs(design.burn,support,transport)...)
            catch err
                err isa ErrorException && err.msg=="net mirror outflow reversed" || rethrow()
                throw(DomainError((;particle_rate_s_inv=Float64(support.particle_rate),
                    ion_cooling_s_inv=support.ion_cooling,electron_cooling_s_inv=support.electron_cooling,loss_cone=transport.loss_cone,
                    dt_s=support.dt),err.msg))
            end
        end
        (;mhd,hybrid,field,terminal_input,transport,orbit,closed_sol,support,window)
    end
    result,feedback=if finite_beta_feedback
        log_beta=(i,data)->case_evidence("finite_beta_iteration_$i",data)
        log_backtrack=data->case_evidence("finite_beta_backtrack_$(data.backtracks)",data)
        solved=reactor_beta_feedback(coupled_window,mhd_inputs;max_iters=max_beta_iters,damping=beta_damping,
            rtol=beta_rtol,thermal_weights,progress=log_beta,max_backtracks=max_beta_backtracks,on_backtrack=log_backtrack)
        case_evidence("finite_beta_equilibrium_feedback",last(solved))
        solved
    else
        coupled_window(mhd_inputs),(;converged=false,beta_residual=Inf,pressure_residual=Inf,field_residual=Inf,iterations=0)
    end
    result,feedback
end

function reactor_coolant_channels(channels,magnetic_field;threaded=true)
    Plant.independent_plant_map(channels;threaded) do c
        Plant.liquid_metal_channel(c.path_m,c.x_edges,c.y_edges,c.fluid_mask;magnetic_field,c.parameters...)
    end
end

"""Run all seven existing physics components on shared inputs and retain their gaps.

`design` holds the assembly plus physical `mhd`, `kinetics`, `orbit`, `burn`,
`neutronics` and `plant` inputs. `fidelity` contains numerical overrides for
the corresponding stages. It never changes materials, powers or acceptance
thresholds. Burn input has `controls`, `support` and `window` fields; plant
input has `parameters`, `channels`, `target_faces`, `wall_power_ports` and
`coolant_field` (:total or an explicitly approximate :vacuum). Target faces
may carry physical patch areas where the thermal and physical meshes differ.
Alternatively `plant.warm_layout` supplies an embedded physical coolant
layout, solid and winding cards, and planar receiver patches. Each numerical
`fidelity.plant` then rebuilds all dependent fields on the same new grid.
Open geometry can declare external target pipes with physical channel indices
for each end and the parameters of the validated pipe model.
Embedded passages can declare `external_loops` keyed by primary loop for
shared supply/return losses and the return head on the warm structure.
An optional `hybrid` input supplies the physical initial alpha cohort and
collision settings for the two-way Hybrid evolution of the same MHD state.
The burn window must supply its own explicit initial populations.
Alternatively, `burn.terminal_impurities` sets trace plasma impurities for a
population sampled from the candidate Hybrid species. `kinetics.terminal_hybrid`
traces the live Hybrid field before building GK inputs.

The actual integrated burn supplies neutron rate/mean energy, auxiliary
work, tritium throughput and the energy spectrum of recorded fast-alpha
losses. The mean-energy neutron source, frozen MHD/GK response and unresolved
direction and collector acceptance of the DEC source remain approximations.
"""
function evaluate_l5_full_reactor(design;fidelity,progress=(stage,seconds)->nothing,refinement_reference=nothing,
        screening_mode::Bool=true,finite_beta_feedback::Bool=get(design,:finite_beta_feedback,false),
        max_beta_iters::Int=4,beta_damping::Real=0.5,beta_rtol::Real=1e-2)
    F=FusionConceptStage01;N=Neutronics;P=Plant
    verification_config=get(get(design,:mainline_verification,NamedTuple()),:config,Dict())
    declared_fuel=get(design,:fuel,get(verification_config,"fuel_mixture",get(verification_config,"dt_fuel",nothing)))
    applicability=fuel_applicability(declared_fuel)
    applicability.applicable || return (;applicability...,all_seven_components_computed=false,
        full_physics_verified_net_gain=false,limitations=[applicability.reason])
    fuel_spec=applicability.fuel
    max_beta_iters>=1 && 0<beta_damping<=1 && 0<beta_rtol<1 || throw(ArgumentError("invalid finite-beta feedback controls"))
    assembly=design.assembly;volumes=reactor_source_volumes(assembly)
    case_evidence=get(design,:case_evidence,(stage,data)->nothing)
    settings(name,base)=merge(base,get(fidelity,name,NamedTuple()))
    elapsed=Dict{String,Float64}()
    function measured(work,stage)
        started=time_ns();result=work();seconds=(time_ns()-started)*1e-9
        elapsed[stage]=seconds;progress(stage,seconds);result
    end
    (get(design.burn.window,:initial_population,nothing)!==nothing ||
        get(design.burn,:terminal_impurities,nothing)!==nothing) ||
        throw(ArgumentError("a full reactor evaluation requires an explicit initial burn population"))
    burn_settings=settings(:burn,design.burn.support)
    warm_layout=get(design.plant,:warm_layout,nothing)
    plant_fidelity=get(fidelity,:plant,NamedTuple())
    plant_input=if warm_layout===nothing
        merge(design.plant,(;parameters=merge(design.plant.parameters,plant_fidelity)))
    else
        measured("warm_plant_discretization") do
            benchmark_k_warm_plant(assembly,design.plant;mapping=get(design,:mapping,nothing),plant_fidelity...)
        end
    end
    plant_parameters=plant_input.parameters
    grid=plant_parameters.grid;n=length(grid.volumes_m3)
    mapping_inputs=get(design,:mapping,nothing)
    physical_topology=mapping_inputs===nothing ? nothing : get(mapping_inputs.geometry,"metric",nothing)
    open_geometry=physical_topology=="cylindrical"
    dec_declaration=get(plant_input,:dec_stages,nothing)
    axial_target=get(assembly,:axial_target,nothing)
    closed_target=get(assembly,:closed_target,nothing)
    dec_declaration===nothing || open_geometry || throw(ArgumentError("axial DEC requires the mapped open-cylinder geometry"))
    get(plant_parameters,:dec,nothing)===nothing || throw(ArgumentError("declare DEC stages at the burn-window boundary"))
    controls=design.burn.controls
    length(controls)==6 && all(v->isfinite(v)&&0<=v<=1,controls) ||
        throw(ArgumentError("six bounded burn controls required"))
    target_area=burn_settings.target_area_m2*(1+16controls[4])
    if axial_target!==nothing
        open_geometry && isapprox(target_area,axial_target.projected_area_m2;rtol=1e-12,atol=0) ||
            throw(ArgumentError("the burn target area must match the installed axial target bays"))
    end
    if closed_target!==nothing
        physical_topology=="toroidal" && isapprox(target_area,closed_target.area_m2;rtol=1e-12,atol=0) ||
            throw(ArgumentError("the burn target area must match the installed toroidal limiter bays"))
    end
    target_footprint_areas(grid,plant_input.target_faces,target_area)
    result,feedback=reactor_coupled_burn(design,fidelity,fuel_spec;trace_end_apertures=dec_declaration!==nothing,
        progress,measured,finite_beta_feedback,max_beta_iters,beta_damping,beta_rtol)
    (;mhd,hybrid,field,terminal_input,transport,orbit,closed_sol,support,window)=result
    window_evidence=quasi_stationary_burn_evidence(window)
    case_evidence("burn_SOL",(;target_heat_flux_W_m2=window.target_heat_flux_W_m2,
        fusion_power_W=window.fusion_power_W,quasi_stationary=window_evidence!==nothing,
        integration_steps=window.steps,integration_step_s=window.integration_step_s,
        sol_boundary_continuations=window.sol_boundary_continuations,maximum_sol_iterations=window.maximum_sol_iterations,
        measurement_start_s=window.time_start_s,measurement_end_s=window.time_end_s,
        independent_balance=window.balance.independent_balance,
        numerical_floor_injection_J=window.balance.numerical_floor_injection_J))
    sources=burn_neutron_sources(assembly,window;volume_m3=support.volume)
    surface=reactor_surface_heat(window,grid,plant_input.target_faces,plant_input.wall_power_ports)
    dec=dec_declaration===nothing ? nothing : measured("burn_window_DEC") do
        burn_window_dec(window,dec_declaration,orbit)
    end
    # Warm material heat and each cold winding have distinct MC bins. Gaps
    # in their combined coverage are rejected by evaluate_plant_3d.
    voxels=reactor_heat_voxels(assembly,grid;cell_regions=get(plant_input,:thermal_cell_regions,nothing),
        reference_projection=hasproperty(design,:envelope_provenance))
    neutron_settings=settings(:neutronics,design.neutronics.settings)
    all(k->!(k in (:seed,:voxel_index,:retain_events,:regional_covariance,:spatial_covariance,
                  :receiver_count,:primary_receiver)),keys(neutron_settings)) ||
        throw(ArgumentError("the coupled evaluator owns shared heat bins and reaction evidence"))
    inventory=get(design.neutronics,:initial_nuclear_mass_energy_J,
        mapping_inputs===nothing ? nothing : get(mapping_inputs.parameters,:initial_nuclear_mass_energy_J,nothing))
    inventory===nothing && throw(ArgumentError("declare the physical nuclear inventory for the same assembly"))
    length(inventory)==length(sources.sources) || throw(DimensionMismatch("source-bin nuclear inventories"))
    mapping_inputs===nothing || length(mapping_inputs.shell_geometry.centers)==length(sources.sources) ||
        throw(DimensionMismatch("mainline and sampled source shells differ"))
    receivers=mapping_inputs===nothing ? nothing : N.benchmark_i_receivers(assembly)
    receive=receivers===nothing ? NamedTuple() :
        (;receiver_count=length(assembly.region_roles),primary_receiver=(point,region,direction)->region)
    spatial_covariance=isempty(get(neutron_settings,:winding_nextflight_regions,()))
    raw=measured("neutron_photon_transport") do
        [N.run_neutron_photon_transport(assembly.geometry,design.neutronics.materials,source;
            neutron_settings...,receive...,seed=design.neutronics.seed+i-1,voxel_index=voxels.voxel_index,retain_events=true,
            regional_covariance=:energy_conditioning,spatial_covariance) for (i,source) in enumerate(sources.sources)]
    end
    if receivers!==nothing
        all(r->isempty(setdiff(findall(>(0),r.primary_incidence_per_source),receivers.regions)),raw) ||
            throw(ArgumentError("observed primary incidence includes unresolved receiver areas"))
        raw=[merge(r,(;primary_incidence_per_source=r.primary_incidence_per_source[receivers.regions],
            primary_incidence_standard_error=r.primary_incidence_standard_error[receivers.regions])) for r in raw]
    end
    aggregate_reactions=get(design.neutronics,:aggregate_reactions,Dict())
    transports=[bounded_reactor_transport(r,design.neutronics.materials,initial,voxels.cell_count;
            aggregate_reactions,voxels.relocated_tag_offset)
        for (r,initial) in zip(raw,inventory)]
    weights=sources.rates_s/sum(sources.rates_s)
    TBR=sum(weights[i]*transports[i].mean[7] for i in eachindex(transports))
    TBR_error=sqrt(sum((weights[i]*transports[i].standard_error[7])^2 for i in eachindex(transports)))
    TBR_sampling_lower=TBR-3TBR_error
    neutron_audit=maximum(r.balance.relative_defect for r in transports)
    eV_J=F.Types.SI_ELEMENTARY_CHARGE_C
    heat_transfer=(;physical_receiver_radius_m=voxels.physical_receiver_radius_m,
        physically_located_fallback_W=sum(r.physical_receiver_heat_eV_per_source*rate*eV_J
            for (r,rate) in zip(transports,sources.rates_s)),
        contiguous_material_fallback_W=sum(r.contiguous_receiver_heat_eV_per_source*rate*eV_J
            for (r,rate) in zip(transports,sources.rates_s)),
        relocated_heat_W=sum(r.relocated_heat_eV_per_source*rate*eV_J for (r,rate) in zip(transports,sources.rates_s)),
        largest_index_relocation_ring=maximum(r.largest_heat_relocation_ring for r in transports))
    case_evidence("neutron_photon_transport",(;minimum_histories=minimum(r.histories for r in raw),
        maximum_conservation_defect=neutron_audit,TBR,TBR_standard_error=TBR_error,TBR_sampling_lower,heat_transfer))
    plant_input.coolant_field in (:total,:vacuum) || throw(ArgumentError("unknown coolant field boundary"))
    coolant_field=plant_input.coolant_field==:total ? field : shared_reactor_field(assembly)
    embedded=get(plant_input,:embedded_coolant,nothing)
    embedded===nothing || embedded.geometry_sha256==assembly.geometry_sha256 ||
        throw(ArgumentError("coolant paths belong to a different physical irradiation geometry"))
    channel_inputs=embedded===nothing ? plant_input.channels : [plant_input.channels;embedded.channels]
    channels=measured("coolant_hydraulics") do
        reactor_coolant_channels(channel_inputs,x->first(coolant_field.sample(x)))
    end
    warm_coolant_loops=nothing
    if embedded!==nothing
        base=plant_parameters.thermal_connections
        embedded_channels=channels[length(plant_input.channels)+1:end]
        loop_cards=get(embedded,:external_loops,nothing)
        if loop_cards!==nothing
            get(embedded,:external_hydraulic,nothing)===nothing ||
                throw(ArgumentError("warm external pipe work is both calculated and declared"))
            warm_coolant_loops=measured("warm_coolant_supply_return") do
                benchmark_k_external_coolant_loops(embedded.maps,embedded_channels,loop_cards)
            end
        end
        if warm_layout!==nothing && get(design,:case_evidence,nothing)!==nothing
            vessel_regions=Set(p.region for p in warm_layout.layout.passages if assembly.region_roles[p.host_region]==:vessel)
            if !isempty(vessel_regions)
                vessels=[(;p.name,p.primary_loop,h.pressure_drop_Pa,h.hydraulic_power_W,h.flow_m3_s,
                        flow_segment_lengths_m=vec(sum(abs,diff(p.channel.path_m;dims=2);dims=1)))
                    for (p,h) in zip(embedded.maps,embedded_channels) if p.region in vessel_regions]
                power_W=sum(v.hydraulic_power_W for v in vessels)
                loop_names=Set(v.primary_loop for v in vessels)
                loops=warm_coolant_loops===nothing ? NamedTuple[] : filter(l->l.name in loop_names,warm_coolant_loops.loops)
                case_evidence("vessel_coolant_hydraulics",(;passages=vessels,hydraulic_power_W=power_W,grid_shape=Plant.thermal_grid_shape(grid),
                    electrical_pump_power_W=power_W/plant_parameters.power_services.pump_efficiency,shared_loops=loops))
            end
        end
        return_drop=warm_coolant_loops===nothing ? Dict{String,Float64}() : warm_coolant_loops.upper_return_drop_Pa
        supply=benchmark_k_coolant_connections(embedded.maps,embedded_channels;upper_return_drop_Pa=return_drop)
        inside=supply.thermal_connections
        inlet_offset=length(get(base,:inlets,Tuple[]));outlet_offset=length(get(base,:outlets,Tuple[]))
        circuits=[merge(s,(;inlet=s.inlet .+ inlet_offset,outlet=s.outlet .+ outlet_offset)) for s in supply.primary_streams]
        thermal_connections=merge(base,(;flows=[get(base,:flows,Tuple[]);inside.flows],
            inlets=[get(base,:inlets,Tuple[]);inside.inlets],outlets=[get(base,:outlets,Tuple[]);inside.outlets]))
        wall_model=benchmark_k_coolant_wall_load(plant_parameters.wall_model,supply.fluid_pressure,grid)
        plant_parameters=merge(plant_parameters,(;thermal_connections,wall_model,
            primary_streams=[plant_parameters.primary_streams;circuits]))
    end
    piping=get(plant_input,:external_target_pipes,nothing)
    piping===nothing || open_geometry || throw(ArgumentError("external target pipe model requires mapped open geometry"))
    external_pipes=piping===nothing ? nothing : measured("external_target_pipes") do
        reactor_external_target_pipes(assembly,channels,piping)
    end
    external_hydraulic_W=external_pipes===nothing ? get(plant_parameters,:external_hydraulic_power_W,0.) :
        external_pipes.nominal_hydraulic_W
    external_hydraulic_allowance_W=external_pipes===nothing ? 0. : external_pipes.magnetic_allowance_W
    coolant_return=embedded===nothing ? nothing :
        (warm_coolant_loops===nothing ? get(embedded,:external_hydraulic,nothing) : warm_coolant_loops)
    if coolant_return!==nothing
        all(x->isfinite(x) && x>=0,(coolant_return.nominal_W,coolant_return.allowance_W)) ||
            throw(ArgumentError("finite nonnegative exterior coolant work and uncertainty required"))
        external_hydraulic_W+=coolant_return.nominal_W
        external_hydraulic_allowance_W+=coolant_return.allowance_W
    end
    source_powers=reactor_burn_plant_source(window)
    !hasproperty(plant_parameters.power_services,:fuel_feed_enthalpy_W) ||
        throw(ArgumentError("the coupled plant fuel enthalpy comes from the measured burn window"))
    service_inputs=plant_parameters.power_services
    separate_fuel_supply=hasproperty(service_inputs,:fuel_feed_heater_efficiency)
    heater_efficiency=get(service_inputs,:fuel_feed_heater_efficiency,service_inputs.wall_plug_efficiency)
    services=merge(service_inputs,(;source_powers.auxiliary_deposited_W,source_powers.fuel_feed_enthalpy_W,
        fuel_feed_heater_efficiency=heater_efficiency))
    fuel=merge(plant_parameters.fuel_parameters,(;source_powers.burn_fraction))
    cell_map=Dict(i=>(i<=n ? i : 0) for i in 1:n+length(assembly.winding_regions))
    plant=measured("thermal_FEA_fuel_electric") do
        P.evaluate_plant_3d(transports,sources.rates_s;merge(plant_parameters,
            (;surface_fluxes=surface.fluxes,hydraulic_channels=channels,winding_regions=assembly.winding_regions,
                all_coils=assembly.mainline_coils,power_services=services,fuel_parameters=fuel,
                external_hydraulic_power_W=external_hydraulic_W,
                thermal_evidence=data->begin
                    regions=get(plant_input,:thermal_cell_regions,nothing)
                    hotspots=regions===nothing ? data.hotspots : map(data.hotspots) do spot
                        region=regions[spot.cell]
                        material_region=assembly.geometry.regions[region]
                        conductive_faces=map(spot.conductive_faces) do face
                            neighbour=assembly.geometry.regions[regions[face.cell]]
                            merge(face,(;region=neighbour.name,material=neighbour.material))
                        end
                        merge(spot,(;region=material_region.name,region_index=region,material=material_region.material,
                            conductive_faces))
                    end
                    case_evidence("warm_thermal_balance",merge(data,(;hotspots)))
                end,
                thermal_field_evidence=get(design,:warm_thermal_field_evidence,nothing)===nothing ? nothing :
                    (thermal,nuclear)->design.warm_thermal_field_evidence(thermal,nuclear,
                        get(plant_input,:thermal_cell_regions,nothing)),
                wall_evidence=wall->case_evidence("wall_HEX8",reactor_wall_stress_evidence(wall,assembly,
                    get(plant_input,:thermal_cell_regions,nothing))),
                transport_cell_map=cell_map,operating_evidence=window_evidence,dec=dec===nothing ? nothing : dec.lower,
                screening_mode))...)
    end
    mapping=nothing
    if mapping_inputs!==nothing
        m=mapping_inputs
        roles=map(r -> r==:first_wall ? :wall : r in (:blanket,:winding) ? r : :other,assembly.region_roles)
        parameters=merge(m.parameters,(;initial_nuclear_mass_energy_J=inventory,aggregate_reactions,bounded_inclusive=true,
            region_roles=roles,receiver_area_m2=receivers.area_m2,winding_regions=assembly.winding_regions))
        mapping=N.mapped_transport_response(m.geometry,m.shell_geometry,m.magnet,m.surfaces,
            assembly.geometry,transports,design.neutronics.materials;parameters...)
    end
    energy_audit=reactor_energy_audit(window,transports,sources.rates_s,surface.transferred_powers_W,plant.balance;
        dec_transfer_W=dec===nothing ? 0. : dec.lower.incident_ion_power_W)
    domains=Dict{String,Any}("plasma_core"=>window.balance.domains[1].maximum_error,
        "fast_alpha"=>window.balance.domains[2].maximum_error,"sol_edge"=>window.balance.domains[3].maximum_error,
        "neutronics_blanket_shield"=>neutron_audit,"plant_thermal_electric"=>plant.balance.relative_defect)
    all_five=all(x->x!==nothing&&x<1e-6,values(domains)) && energy_audit!==nothing &&
        energy_audit.balance.relative_defect<1e-6
    complete_coolant_power=embedded===nothing || coolant_return!==nothing
    kinetic_allowance=reactor_kinetic_allowance(transport.turbulence_bound,support)
    power_bound=complete_coolant_power && plant.power.bop_feasible ? reactor_plant_gain_bound(plant,window,transports,sources.rates_s,plant_parameters,services,
        window_evidence,refinement_reference,dec;external_hydraulic_allowance_W,kinetic_allowance,
        recovered_heat_ports=keys(surface.transferred_powers_W)) : nothing
    limitations=unique(vcat(plant.upstream_limitations,get(design,:limitations,String[]),
        ["MHD cylindrical boundary is not a conforming shaped-wall cut-cell model",
         "neutron spectrum uses the measured mean; spatial emissivity uses the lumped burn model",
         "non-target radiation and charged wall-power footprints require transport resolution",
         "constant-duty fuel projection uses the measured finite-window average"]))
    feedback.converged || push!(limitations,"frozen MHD/GK response has no converged burn-pressure-current feedback")
    !transport.qualified && push!(limitations,"kinetic response did not establish a stationary or damped window")
    transport.qualification_basis=="two_window_absolute_negligible" && push!(limitations,
        "turbulence did not independently attain relative stationarity; two measured windows bound its contribution to total flux and electrical performance")
    mapping===nothing && push!(limitations,"same-case mainline neutron response was not exported")
    hybrid===nothing ? push!(limitations,"two-way six-dimensional alpha/MHD response was not computed") :
        append!(limitations,hybrid.omitted_physics)
    window_evidence===nothing && push!(limitations,"finite burn window did not establish a quasi-stationary power boundary")
    power_bound===nothing && push!(limitations,"same-candidate numerical refinement or operating-window evidence missing")
    plant.power.bop_feasible || push!(limitations,plant.power.failure_reason)
    source_powers.fuel_feed_enthalpy_W>0 && !separate_fuel_supply &&
        push!(limitations,"fuel-feed heating uses the shared auxiliary wall-plug efficiency in the declared electrical boundary")
    plant_input.coolant_field==:vacuum && push!(limitations,"coolant MHD pressure uses the coil field without the plasma perturbation")
    embedded===nothing || push!(limitations,
        "embedded passages use electrically insulating duct exteriors and length-averaged coolant velocity profiles")
    complete_coolant_power || push!(limitations,"embedded passage distribution and return pumping are outside the represented electric boundary")
    warm_coolant_loops===nothing || push!(limitations,
        "warm supply/return use effective pipes with declared fittings, exchanger losses and transverse field bounds; manifold flow is prescribed and balanced by throttling")
    external_pipes===nothing || push!(limitations,"external target pipes use a sampled vacuum-field magnetic allowance; distribution plates are unresolved")
    dec===nothing || push!(limitations,"DEC prompt routing uses finite orbit samples and a Wilson interval; pitch-scattering direction and collector transport are unresolved")
    dec!==nothing && axial_target!==nothing && push!(limitations,
        "downstream target bays leave a central DEC corridor; the prompt upper scenario uses upstream aperture crossings and includes unresolved downstream interception")
    closed_sol===nothing || push!(limitations,
        "the closed SOL uses the mean one-sided path of measured limiter connections; it distributes power uniformly over the declared target faces")
    winding_refinement=reactor_winding_refinement(plant,refinement_reference,assembly.geometry_sha256)
    winding_refinement===nothing || push!(limitations,
        "winding review adds observed grid differences to peak stress and strain; those estimates are not interval proofs")
    floors=full_floor_evidence((;hybrid,transport,burn=window))
    mapped_balance=mapping!==nothing && receivers.quadrature_relative_error<=.01 &&
        maximum(b.relative_defect for b in mapping.balances)<1e-12
    dec_accounted=!open_geometry || dec!==nothing
    get(transport,:local_closed_trace,false) && push!(limitations,
        "The toroidal trace has no periodic seam. The finite-window GK solve uses a reflecting local response.")
    verification=get(design,:mainline_verification,nothing)
    force_finite=get(something(verification,(;)),:force_finite_window,false)
    closure=!force_finite && hybrid!==nothing && transport.qualified && all_five && mapped_balance && power_bound!==nothing &&
        dec_accounted && length(floors)==length(L5_FULL_FLOOR_STAGES) && all(iszero,values(floors))
    !dec_accounted && push!(limitations,"open geometry has no same-window DEC result")
    hifi=nothing
    finite_review=verification!==nothing && get(verification,:review_finite_window,false) &&
        hybrid!==nothing && all_five && mapping!==nothing
    if verification!==nothing && (closure || finite_review)
        try
            hifi=measured("mainline_hifi") do
                review_field=open_geometry || !closure ? field : conservative_terminal_field(merge(hybrid,(;field)))
                reactor_mainline_hifi(verification,assembly,mapping,window,plant,review_field,design,limitations;
                    winding_refinement,beta_feedback=feedback,screening_review=!closure)
            end
        catch err
            (err isa ArgumentError || err isa DomainError) || rethrow()
            push!(limitations,"mainline export: "*sprint(showerror,err))
        end
    end
    pillars_closed=closure && hifi!==nothing && benchmark_k_hifi_ready(Dict("mainline_hifi"=>hifi.bundle))
    verified_net_gain=pillars_closed && F.compute_expected_manifest_net_gain(hifi.bundle)
    if hifi===nothing
        push!(limitations,"same-case mainline verification export is incomplete")
    elseif !pillars_closed
        push!(limitations,"same-case mainline review is limited to the finite observation window")
    end
    kinetic_trace=terminal_input===nothing ? nothing : terminal_input.evidence
    if kinetic_trace!==nothing
        kinetic_trace["neoclassical_trace_points"]=transport.neoclassical_trace_points
        kinetic_trace["gyrokinetic_trace_points"]=transport.gyrokinetic_trace_points
        kinetic_trace["quasi_stationary"]=transport.evolution.quasi_stationary
        kinetic_trace["flux_window_change"]=transport.evolution.flux_window_change
        kinetic_trace["energy_window_change"]=transport.evolution.energy_window_change
        kinetic_trace["qualification_basis"]=transport.qualification_basis
        kinetic_allowance===nothing || merge!(kinetic_trace,Dict("turbulence_absolute_bound"=>transport.turbulence_bound,
            "integrated_turbulence_allowance"=>kinetic_allowance,
            "target_heat_flux_band_W_m2"=>(kinetic_allowance.conductive_W+kinetic_allowance.particle_enthalpy_W)/window.target_area_m2))
    end
    spatial_discretization=get(plant_input,:spatial_discretization,nothing)
    (;applicable=true,fuel_spec,finite_beta_equilibrium_feedback_converged=feedback.converged,
        beta_residual=feedback.beta_residual,beta_feedback=feedback,
        assembly,physical_topology,axial_target,closed_target,closed_sol,mhd,hybrid,field,transport,kinetic_trace,spatial_discretization,orbit,burn=window,neutron_sources=sources,raw_transports=raw,
        transports,mapped_neutronics=mapping,surface,heat_transfer,plant,stage_elapsed_s=elapsed,
        reactor_energy=energy_audit,dec,window_evidence,power_bound,warm_coolant_loops,
        external_target_pipes=external_pipes,mainline_hifi=hifi,winding_refinement,
        refinement_observations=reactor_refinement_observations(plant,window;assembly.geometry_sha256),
        five_domain_relative_defects=domains,five_domain_balances_passed=all_five,
        all_seven_components_computed=hybrid!==nothing,TBR,TBR_standard_error=TBR_error,
        TBR_sampling_lower,Q_eng=plant.Q_eng,Q_eng_diagnostic=plant.power.diagnostic_Q_eng,
        Q_eng_lower=power_bound===nothing ? nothing : power_bound.Q_eng_lower,net_electric_W=plant.power.net_electric_W,
        worst_fea_margin=plant.worst_fea_margin,operating_regime=window_evidence===nothing ? "finite_window" : window_evidence["operating_regime"],
        limitations,whole_gamma1_validated=false,whole_gamma2_validated=false,
        l5_full_all_physics_pillars_closed=pillars_closed,full_physics_verified_net_gain=verified_net_gain)
end
