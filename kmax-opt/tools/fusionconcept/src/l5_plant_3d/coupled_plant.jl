"""Read signed conductive heat entering a cell from its active raster neighbours."""
function thermal_hotspot_conduction(grid,conductivity,temperature,cell,index,widths)
    faces=NamedTuple[]
    if !isempty(grid.material_owner)
        for (i,j,area,di,dj) in grid.neighbours
            (i==cell || j==cell) || continue
            neighbour=i==cell ? j : i
            delta=grid.centres_m[:,neighbour]-grid.centres_m[:,cell]
            axis=argmax(abs.(delta));side=Int(sign(delta[axis]))
            conductance=area/(di/conductivity[i]+dj/conductivity[j])
            push!(faces,(;axis,side,cell=neighbour,temperature_K=temperature[neighbour],
                conductance_W_K=conductance,heat_into_hotspot_W=conductance*(temperature[neighbour]-temperature[cell])))
        end
        return faces
    end
    for axis in 1:3, side in (-1,1)
        next=CartesianIndex(ntuple(a->a==axis ? index[a]+side : index[a],3))
        checkbounds(Bool,grid.cell_index,next) || continue
        neighbour=grid.cell_index[next]
        iszero(neighbour) && continue
        edges=grid.edges_m[axis]
        neighbour_width=edges[next[axis]+1]-edges[next[axis]]
        area=grid.volumes_m3[cell]/widths[axis]
        resistance=widths[axis]/(2conductivity[cell])+neighbour_width/(2conductivity[neighbour])
        conductance=area/resistance
        push!(faces,(;axis,side,cell=neighbour,temperature_K=temperature[neighbour],conductance_W_K=conductance,
            heat_into_hotspot_W=conductance*(temperature[neighbour]-temperature[cell])))
    end
    faces
end

function thermal_hotspot_geometry(grid::ThermalGrid,conductivity,temperature,cell)
    index=CartesianIndices(grid.shape)[grid.cartesian_cells[cell]]
    widths_m=ntuple(a->grid.edges_m[a][index[a]+1]-grid.edges_m[a][index[a]],3)
    (;widths_m,conductive_faces=thermal_hotspot_conduction(grid,conductivity,temperature,cell,index,widths_m))
end

thermal_hotspot_geometry(grid::PartitionedThermalGrid{ThermalGrid},conductivity,temperature,cell)=
    thermal_hotspot_geometry(grid.shared_grid,conductivity,temperature,cell)

function thermal_hotspot_geometry(grid::PartitionedThermalGrid{Nothing},conductivity,temperature,cell)
    i=thermal_part_index(grid,cell)
    cells=thermal_part_cells(grid,i);offset=grid.cell_offsets[i]
    local_result=thermal_hotspot_geometry(grid.parts[i],view(conductivity,cells),view(temperature,cells),cell-offset)
    merge(local_result,(;conductive_faces=[merge(f,(;cell=f.cell+offset)) for f in local_result.conductive_faces]))
end

function primary_enthalpy_meters(thermal,primary_streams,hydraulic_channels)
    inlets=thermal.system.inlets;outlets=thermal.system.outlets
    ports(index)=index isa Integer ? (index,) : index
    sort([i for s in primary_streams for i in ports(s.inlet)])==collect(eachindex(inlets)) &&
        sort([i for s in primary_streams for i in ports(s.outlet)])==collect(eachindex(outlets)) ||
        throw(ArgumentError("primary heat recovery must cover every coolant inlet and outlet exactly once"))
    mass_in=sum(row[2] for row in inlets;init=0.)
    mass_hydraulic=sum(c.mass_flow_kg_s for c in hydraulic_channels;init=0.)
    isapprox(mass_in,mass_hydraulic;rtol=1e-12,atol=0) ||
        throw(DomainError((mass_in,mass_hydraulic),"hydraulic and thermal coolant mass flows disagree"))
    stream_measurements=NamedTuple[]
    for stream in primary_streams
        in_ports=ports(stream.inlet);out_ports=ports(stream.outlet)
        !isempty(in_ports) && !isempty(out_ports) || throw(ArgumentError("a primary loop needs inlets and outlets"))
        first_in=inlets[first(in_ports)];cp=first_in[3];reference=first_in[4]
        m_in=sum(inlets[i][2] for i in in_ports); m_out=sum(outlets[i][2] for i in out_ports)
        isapprox(m_in,m_out;rtol=1e-12,atol=0) && all(inlets[i][3]==cp for i in in_ports) &&
            all(outlets[i][3]==cp for i in out_ports) ||
            throw(ArgumentError("a heat-recovery stream must preserve mass and use a common coolant heat capacity"))
        heat_in=sum(inlets[i][2]*cp*(inlets[i][4]-reference) for i in in_ports)
        offset=reference-thermal.system.reference_temperature_K
        heat_out=sum(outlets[i][2]*cp*(thermal.relative_temperature_K[outlets[i][1]]-offset) for i in out_ports)
        Tin=reference+heat_in/(m_in*cp);Tout=reference+heat_out/(m_out*cp);power=heat_out-heat_in
        push!(stream_measurements,(;heat_W=power,inlet_K=Tin,outlet_K=Tout,mass_flow_kg_s=m_out))
    end
    isapprox(sum(m.heat_W for m in stream_measurements),thermal.outlet_enthalpy_rise_W;rtol=1e-12,atol=0) ||
        error("recovered thermal power does not match actual coolant enthalpy")
    stream_measurements
end

function primary_brayton_cycles(thermal,primary_streams,stream_measurements;screening_mode)
    cycles=NamedTuple[]
    for (stream,measurement) in zip(primary_streams,stream_measurements)
        (;heat_W,inlet_K,outlet_K)=measurement
        heat_W>0 || throw(DomainError(heat_W,"primary stream does not deliver recoverable heat"))
        cycle=try
            co2_brayton_cycle(;heat_input_W=heat_W,source_hot_K=outlet_K,source_return_K=inlet_K,
                stream.cycle_parameters...,strict_domain=!screening_mode)
        catch err
            err isa DomainError || rethrow()
            throw(DomainError(merge(measurement,(;loop=get(stream,:name,"primary"))),err.msg))
        end
        push!(cycles,cycle)
    end
    all(c->c.feasible,cycles) && !isapprox(sum(c.heat_input_W for c in cycles),thermal.outlet_enthalpy_rise_W;rtol=1e-12,atol=0) &&
        error("recovered thermal power does not match actual coolant enthalpy")
    cycles
end

"""Solve the coupled thermal, structural, fuel and electrical plant response.

`source_rates_s` are the actual D-T burn rates of the neutron source bins.
Nuclear deposition is taken from those same transport results. Surface fluxes
must be supplied by the edge/radiation solve on the declared physical faces.
Hydraulic channels are resolved channel results; their dissipated work enters
the thermal mesh and their pump demand enters the electrical boundary once.
External hydraulic work may be declared for the pipes outside that mesh. Its
electric demand is counted and the corresponding heat leaves the boundary.

Each primary stream is `(inlet, outlet, cycle_parameters)` using one-based
thermal inlet/outlet indices or groups that mix in a declared exchanger.
The actual mass-weighted temperatures and enthalpy rise drive each CO2 cycle.
All inlet and outlet ports must be covered exactly.
`wall_model` contains `solid`, `materials`, `settings`; each winding model
contains `sweep`, both materials and `settings` for the existing FEA solver.
The optional `thermal_evidence` callback receives the audited material
temperatures and primary stream measurements before the CO2 cycles and FEA.
`thermal_field_evidence` can summarize the solved field with the same face
conductances used by the energy balance.
The optional `wall_evidence` callback receives the solved wall before winding FEA.
Screening defaults to retaining the two critical Gauss points and global wall
metrics. Set `retain_wall_stress_points=true` to keep every Gauss stress.

This is a coupled engineering calculation, not a whole-reactor certification.
It preserves upstream physical limitations. Without reactor operating evidence
the mainline Q_eng remains closure_required. A confidence bound on Q_eng is
not invented from nominal component values or marginal voxel errors.
"""
function evaluate_plant_3d(transports,source_rates_s;
    breeding_observable=:tritons,
    grid,conductivity_W_m_K,thermal_connections,surface_fluxes,hydraulic_channels,
    winding_regions,wall_model,winding_models,all_coils,primary_streams,
    fuel_parameters,fuel_horizon_s,power_services,temperature_windows,
    dec=nothing,operating_evidence=nothing,transport_cell_map=nothing,external_hydraulic_power_W=0.,finite_fuel_inventory=nothing,
    thermal_evidence=nothing,thermal_field_evidence=nothing,wall_evidence=nothing,
    screening_mode::Bool=false,retain_wall_stress_points=!screening_mode,reduce_thermal_fill=false,
    checkpoint=stage->nothing)
    length(transports)==length(source_rates_s)>0 && all(x->isfinite(x)&&x>0,source_rates_s) ||
        throw(ArgumentError("positive D-T neutron rates for every sampled source bin required"))
    isfinite(external_hydraulic_power_W) && external_hydraulic_power_W>=0 ||
        throw(ArgumentError("external hydraulic work must be finite and nonnegative"))
    n=length(grid.volumes_m3);nuclear=zeros(n);coil_heat=0.;total_nuclear=0.
    source_rate=sum(source_rates_s);tritons=0.
    !isempty(winding_regions) && allunique(winding_regions) || throw(ArgumentError("winding tally regions required"))
    length(all_coils)==length(winding_models)==length(winding_regions) ||
        throw(DimensionMismatch("winding transport, mechanical and field inputs"))
    upstream_limits=String[]
    for (r,rate) in zip(transports,source_rates_s)
        all(i->1<=i<=size(r.regional_mean,2),winding_regions) || throw(BoundsError(r.regional_mean,winding_regions))
        transfer=transport_heat_source(r,grid,rate;require_full_coverage=false,cell_map=transport_cell_map)
        nuclear+=transfer.heat_W;total_nuclear+=transfer.total_transport_heat_W
        coil_heat+=sum(r.regional_mean[1:2,winding_regions])*rate*FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
        # Standalone plant calculations may prescribe an ideal integrated
        # source. An installed reactor routes only its blanket observable.
        breeding_observable in (:tritons,:blanket_lithium_tritons) ||
            throw(ArgumentError("unsupported tritium source"))
        index=only(findall(==(breeding_observable),r.global_observables))
        0<=r.mean[index]<=r.mean[7]+64eps(r.mean[7]) ||
            throw(ArgumentError("invalid tritium source fraction"))
        tritons+=r.mean[index]*rate
        append!(upstream_limits,transfer.transport_limitations)
    end
    coverage_defect=abs(sum(nuclear)+coil_heat-total_nuclear)/max(abs(total_nuclear),floatmin(Float64))
    coverage_defect<1e-12 || throw(DomainError(coverage_defect,"thermal mesh plus winding regions omit or double-count nuclear heat"))
    surface=surface_heat_source(grid,surface_fluxes)
    hydraulic=channel_dissipation_source(grid,hydraulic_channels)
    heat_W=nuclear+surface.heat_W+hydraulic.heat_W
    checkpoint("thermal")
    thermal=if grid isa PartitionedThermalGrid
        solve_partitioned_thermal(grid,conductivity_W_m_K,heat_W;thermal_connections...,reduce_fill=reduce_thermal_fill)
    else
        solve_thermal(assemble_thermal(grid,conductivity_W_m_K;heat_W,thermal_connections...);reduce_fill=reduce_thermal_fill)
    end
    checkpoint("material_limits")
    windows=map(temperature_windows) do window
        cells=window.cells;lower,upper=window.bounds_K
        !isempty(cells) && all(i->1<=i<=n,cells) && isfinite(lower)&&isfinite(upper)&&0<lower<upper ||
            throw(ArgumentError("invalid physical material temperature window"))
        temperatures=view(thermal.temperature_K,cells)
        minimum_K=minimum(temperatures)
        maximum_K,maximum_index=findmax(temperatures)
        (;name=window.name,minimum_K,maximum_K,maximum_cell=cells[maximum_index],bounds_K=window.bounds_K,
            margin=min(minimum_K-lower,upper-maximum_K)/(upper-lower))
    end
    isempty(windows) && throw(ArgumentError("material temperature limits must be declared"))
    subdomain_defects=get(thermal,:subdomain_relative_defects,Float64[])
    thermal.balance.relative_defect<1e-12 && all(<(1e-12),subdomain_defects) || throw(DomainError((;
        thermal_relative_defect=thermal.balance.relative_defect,balance_refinements=thermal.balance_refinements,
        external_heat_W=thermal.external_heat_W,outlet_enthalpy_rise_W=thermal.outlet_enthalpy_rise_W,
        boundary_heat_loss_W=thermal.boundary_heat_loss_W,subdomain_defects,temperature_windows=windows),"coupled thermal energy balance failed"))
    thermal_field_evidence===nothing || thermal_field_evidence(thermal,nuclear)
    stream_measurements=primary_enthalpy_meters(thermal,primary_streams,hydraulic_channels)
    if thermal_evidence!==nothing
        primary_loops=[merge(m,(;name=get(s,:name,"primary"))) for (s,m) in zip(primary_streams,stream_measurements)]
        hotspots=map(windows) do window
            cell=window.maximum_cell
            location=thermal_hotspot_geometry(grid,conductivity_W_m_K,thermal.temperature_K,cell)
            (;name=window.name,cell,temperature_K=window.maximum_K,centre_m=Tuple(grid.centres_m[:,cell]),location...,
                volume_m3=grid.volumes_m3[cell],conductivity_W_m_K=conductivity_W_m_K[cell],
                nuclear_heat_W=nuclear[cell],surface_heat_W=surface.heat_W[cell],hydraulic_heat_W=hydraulic.heat_W[cell])
        end
        thermal_evidence((;temperature_windows=windows,primary_loops,hotspots,
            thermal_relative_defect=thermal.balance.relative_defect,balance_refinements=thermal.balance_refinements,subdomain_defects,
            coolant_heat_W=thermal.outlet_enthalpy_rise_W,exterior_loss_W=thermal.boundary_heat_loss_W,
            total_heat_W=thermal.external_heat_W,nuclear_coverage_defect=coverage_defect,
            surface_heat_W=surface.total_power_W,
            warm_nuclear_heat_W=sum(nuclear),mapped_hydraulic_heat_W=hydraulic.hydraulic_power_W))
    end
    checkpoint("conversion")
    cycles=primary_brayton_cycles(thermal,primary_streams,stream_measurements;screening_mode)
    checkpoint("wall")
    wall=if grid isa PartitionedThermalGrid{ThermalGrid}
        evaluate_partitioned_wall(wall_model,thermal,grid;retain_stress_points=retain_wall_stress_points,checkpoint)
    elseif grid isa PartitionedThermalGrid
        evaluate_partitioned_wall(wall_model,thermal,grid)
    else
        evaluate_wall_fea(wall_model.solid,thermal,wall_model.materials;
            retain_stress_points=retain_wall_stress_points,checkpoint,wall_model.settings...)
    end
    wall_evidence===nothing || wall_evidence(wall)
    if hasproperty(wall,:solution)
        free_defect=max(wall.solution.relative_equilibrium_residual,wall.stress_equilibrium_relative_defect)
        max(free_defect,wall.net_force_relative_defect)<1e-12 ||
            throw(DomainError((;free_equilibrium_relative_defect=free_defect,wall.net_force_relative_defect),
                "independent HEX8 force balance failed"))
    end
    checkpoint("winding")
    windings=independent_plant_map(winding_models) do w
        evaluate_winding_fea(w.sweep,all_coils,w.winding_material,w.support_material;w.settings...)
    end
    checkpoint("fuel")
    fuel_model=if fuel_parameters===nothing
        finite_fuel_inventory!==nothing && 0<=finite_fuel_inventory.relative_defect<1e-6 ||
            throw(ArgumentError("a finite fuel projection needs an audited same-window tritium inventory"))
        nothing
    else
        TritiumFuelCycle(;burn_atoms_s=source_rate,TBR=tritons/source_rate,fuel_parameters...)
    end
    fuel=fuel_model===nothing ? (;status="finite_inventory_only",finite_inventory=finite_fuel_inventory,
        reason="measured core fuel supply and exhaust cannot define a physical constant-duty projection") :
        merge(tritium_startup_inventory(fuel_model;horizon_s=fuel_horizon_s),(;finite_inventory=finite_fuel_inventory))
    power=plant_power_balance(cycles,dec;hydraulic_power_W=hydraulic.hydraulic_power_W+external_hydraulic_power_W,
        coil_nuclear_heat_W=coil_heat,operating_evidence,power_services...,allow_infeasible_cycles=screening_mode)
    # Internal primary enthalpy and hydraulic-work transfers cancel here.
    # The remaining boundary includes the independent surface/nuclear inputs,
    # all electrical recirculation and the actual rejected/exported powers.
    SI=FusionConceptStage01.Types
    kind=SI.TypedPhysicalType(SI.parse_si_unit("J"),SI.FieldShape())
    typed(x)=FusionConceptStage01.TypedPhysicalValue(Float64(x),kind)
    terms=Dict("nuclear_heat"=>typed(total_nuclear),"surface_heat"=>typed(surface.total_power_W),
        "cold_static_heat"=>typed(power_services.cold_static_heat_W-get(power_services,:lead_electric_W,0.)),
        "recirculating_electric"=>typed(power.recirculating_electric_W),
        "gross_electric"=>typed(-power.gross_electric_W),"plant_rejected_heat"=>typed(-power.rejected_heat_W),
        "thermal_boundary_loss"=>typed(-thermal.boundary_heat_loss_W),
        "auxiliary_transfer_to_plasma"=>typed(-power_services.auxiliary_deposited_W),
        "DEC_incident_ions"=>typed(dec===nothing ? 0. : dec.incident_ion_power_W),
        "DEC_secondary_escape"=>typed(dec===nothing ? 0. : -dec.secondary_electron_escape_W))
    if haskey(power.balance.signed_contributions,"fuel_feed_transfer_to_plasma")
        terms["fuel_feed_transfer_to_plasma"]=typed(power.balance.signed_contributions["fuel_feed_transfer_to_plasma"])
    end
    if external_hydraulic_power_W>0
        terms["external_coolant_work_rejected"]=typed(-external_hydraulic_power_W)
    end
    scale=sum(abs(v.value) for v in values(terms))
    balance=FusionConceptStage01.independent_balance(typed(0.),typed(0.),terms;
        required=collect(keys(terms)),scale,tolerance=1e-6)
    isempty(windows) && throw(ArgumentError("material temperature limits must be declared"))
    fea_margin=min(wall.worst_yield_margin,minimum(w.support_yield_margin for w in windings),
        minimum(w.strain_margin/(w.strain_margin+w.winding_elastic_strain_peak) for w in windings))
    limits=unique(vcat(upstream_limits,wall.omitted_physics,[p for w in windings for p in w.omitted_physics],
        [p for c in hydraulic_channels for p in c.omitted_physics]))
    (;thermal,wall,windings,hydraulic,external_hydraulic_power_W,fuel_model,fuel,cycles,stream_measurements,power,balance,
        nuclear_heat_W=total_nuclear,coil_nuclear_heat_W=coil_heat,surface_heat_W=surface.total_power_W,
        nuclear_mapping_relative_defect=coverage_defect,breeding_observable,TBR=tritons/source_rate,source_rate_s=source_rate,
        temperature_windows=windows,worst_temperature_margin=minimum(w.margin for w in windows),
        worst_fea_margin=fea_margin,Q_eng=power.Q_eng,Q_eng_lower=nothing,
        uncertainty_status="coupled temperature/efficiency and upstream model bounds not yet supplied",
        upstream_limitations=limits,whole_gamma2_validated=false,
        l5_full_all_physics_pillars_closed=false,full_physics_verified_net_gain=false)
end
