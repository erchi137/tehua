using SHA, TOML, LinearAlgebra
include(joinpath(@__DIR__, "validate_l5_gamma1.jl"))
include(joinpath(@__DIR__, "..", "src", "l5_plant_3d", "L5Plant3D.jl"))
include(joinpath(@__DIR__, "..", "src", "l5_edge_burn", "L5EdgeBurn.jl"))

const P = L5Plant3D
const N = L5Neutronics
const GAMMA2_SCHEMA = "l5_benchmark_j_plant_v1"
const GAMMA2_OUT = joinpath(GAMMA1_ROOT, "runs", "l5-gamma2-validation", "plant_fea_oracle_truth.toml")
const GAMMA2_CODE = vcat(GAMMA1_CODE, ["src/law_shell_magnet_engineering.jl","src/l5_plant_3d", "scripts/run_l5_gamma2.jl", "scripts/validate_l5_gamma2.jl"])

function benchmark_j_irradiation_cases(irradiation)
    front=irradiation["acceptance_front_indices"]
    audits=irradiation["independent_audits"]
    irradiation["whole_gamma1_validated"] && length(front)>=3 && allunique(front) &&
        all(i->checkbounds(Bool,audits,i) && audits[i]["acceptance_qualified"],front) ||
        throw(ArgumentError("Benchmark J requires the qualified Benchmark I front"))
    cases=Dict{String,Any}()
    for i in front
        row=audits[i]
        get!(cases,row["topology"]) do
            Dict("audit_index"=>i,"geometry_sha256"=>row["geometry_sha256"])
        end
    end
    cases
end

function load_benchmark_j_inputs(irradiation_path,edge_path)
    irradiation=validate_l5_gamma1(irradiation_path)
    benchmark_j_irradiation_cases(irradiation)
    edge=L5EdgeBurn.read_signed(edge_path,"l5_full_kinetic_convergence_result_v1")
    edge["kind"]=="edge" && edge["level"]==2 && edge["status"]=="computed" || error("refined edge input required")
    levels=map(0:1) do level
        path=replace(edge_path,r"_level2\.toml$"=>"_level$(level).toml")
        path!=edge_path || throw(ArgumentError("edge receipt filename must end in _level2.toml"))
        p=L5EdgeBurn.read_signed(path,"l5_full_kinetic_convergence_result_v1")
        p["kind"]=="edge" && p["case_index"]==edge["case_index"] && p["level"]==level &&
            p["status"]=="computed" && p["source_sha256"]==edge["source_sha256"] &&
            p["input_sha256"]==edge["input_sha256"] || error("edge refinement inputs differ")
        p
    end
    observations=edge["measurement"]["observations"]
    band(field)=maximum(abs(p["measurement"]["observations"][field]-observations[field]) for p in levels)
    load=merge(observations,Dict("target_grid_band_MW_m2"=>band("q_target_MW_m2"),
        "auxiliary_grid_band_MW"=>band("auxiliary_MW")))
    (;irradiation,edge=load,
        irradiation_sha256=bytes2hex(sha256(N.experiment_payload_bytes(irradiation))),
        edge_sha256=L5EdgeBurn.Receipts.payload_sha256(edge),
        edge_level_sha256=[L5EdgeBurn.Receipts.payload_sha256(p) for p in levels])
end

function benchmark_j_cycle(heat_W, heat_capacity_W_K, inlet_K)
    P.co2_brayton_cycle(;heat_input_W=heat_W,source_hot_K=inlet_K+heat_W/heat_capacity_W_K,source_return_K=inlet_K,
        sink_K=295.,compressor_inlet_K=310.,low_pressure_Pa=8e6,high_pressure_Pa=20e6,
        turbine_efficiency=.9,compressor_efficiency=.85,generator_efficiency=.97,
        recuperator_effectiveness=.85,minimum_pinch_K=10.,hot_side_pressure_loss_fraction=.01,
        cold_side_pressure_loss_fraction=.01)
end

function benchmark_j_cooling(coil,mode,fraction)
    c=N.FusionConceptStage01.benchmark_refrigerator(coil.magnet,coil.g["magnet_engineering"],mode)
    merge(c,(;cold_static_heat_W=c.cold_static_heat_W*fraction,lead_electric_W=c.lead_electric_W*fraction))
end

function benchmark_j_sector(coil_design, irradiation, edge, controls; fine=false, search=false, temperatures_only=false,
        refrigerator="legacy_295")
    velocity, channel_width, structural_width, inlet_K, support_ratio, processing_s = controls
    exposed_face_fraction = .06
    length_m = .22
    channel_half = channel_width/2
    half_width = channel_half + structural_width
    resolution = fine ? 2 : 1
    coolant = collect(range(-channel_half, channel_half; length=4resolution+1))
    frame = vcat(collect(range(-half_width, -channel_half; length=2resolution+1))[1:end-1],
        coolant, collect(range(channel_half, half_width; length=2resolution+1))[2:end])
    z = collect(range(0., length_m; length=4resolution+1))
    grid = P.thermal_grid(frame, frame, z)
    centers = (frame[1:end-1] + frame[2:end])/2
    fluid_cross = [abs(x) < channel_half && abs(y) < channel_half for x in centers, y in centers]
    cartesian = CartesianIndices(grid.shape)
    material = [!fluid_cross[cartesian[cell][1],cartesian[cell][2]] for cell in grid.cartesian_cells]
    coils = coil_design.magnet.coils
    # A coupon at a declared outer-midplane location. It uses the same winding field.
    origin = [get(coil_design.g, "major_radius_m", 0.) + last(coil_design.shells.edges) + .15, 0., -length_m/2]
    pointfield = N.FusionConceptStage01.Physics.prepare_coil_point_field(coils)
    field = p -> N.FusionConceptStage01.Physics.coil_point_magnetic_field(pointfield, Tuple(origin + collect(p)))
    conductivity = fill(1.2e6, size(fluid_cross))
    conductivity[fluid_cross] .= 8e5
    path = vcat(zeros(2,length(z)), reshape(z,1,:))
    channel = P.liquid_metal_channel(path, frame, frame, fluid_cross; viscosity_Pa_s=.0018,
        electrical_conductivity_S_m=conductivity, density_kg_m3=9200., mean_velocity_m_s=velocity, magnetic_field=field)
    dissipation = P.channel_dissipation_source(grid, [channel])
    flow = Tuple[]; inflow = Tuple[]; outflow = Tuple[]
    cellmass = channel.mass_flow_kg_s/count(fluid_cross)
    cp = 190.
    for i in axes(fluid_cross,1), j in axes(fluid_cross,2)
        fluid_cross[i,j] || continue
        cells = grid.cell_index[i,j,:]
        push!(inflow, (first(cells), cellmass, cp, inlet_K))
        push!(outflow, (last(cells), cellmass, cp))
        append!(flow, [(cells[k], cells[k+1], cellmass, cp) for k in 1:length(cells)-1])
    end
    roles = irradiation["region_roles"]
    eV_J = N.FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
    footprint = 2half_width*length_m
    fraction = footprint/irradiation["first_wall_uncut_inner_area_m2"]
    fraction < 1 || throw(DomainError(fraction, "coupon exceeds physical source area"))
    warm = sum(q for (r,q) in zip(roles,irradiation["regional_heat_eV_per_source"]) if r == "first_wall") *
        irradiation["source_rate_s"] * eV_J * fraction
    # The existing H result supplies the load envelope. The footprint is declared as a
    # commissioning support on this coupon, independently of any closed reactor claim.
    q_surface = edge["q_target_MW_m2"]*1e6
    exposed = [(i, q_surface*exposed_face_fraction) for (i,f) in enumerate(grid.boundary) if f.axis==1 && f.side == -1]
    surface = P.surface_heat_source(grid, exposed)
    weights = grid.volumes_m3 .* material; weights ./= sum(weights)
    thermal = P.solve_thermal(P.assemble_thermal(grid, [solid ? 28. : 16. for solid in material];
        flows=flow, inlets=inflow, outlets=outflow, heat_W=warm*weights+surface.heat_W+dissipation.heat_W))
    solid_T=thermal.temperature_K[material]
    temperatures_only && return extrema(solid_T)
    mesh = P.solid_thermal_mesh(grid, material)
    anchors = Dict(3i-3+k => 0. for i in axes(mesh.mesh.coordinates,2) for k in 1:3 if mesh.mesh.coordinates[3,i] == 0.)
    pressure_faces = Tuple[]
    for f in mesh.exposed_faces
        idx = cartesian[grid.cartesian_cells[mesh.thermal_cells[f.element]]]
        j = CartesianIndex(ntuple(k->idx[k]+(k==f.axis ? f.side : 0),3))
        checkbounds(Bool, cartesian, j) && fluid_cross[j[1],j[2]] || continue
        gauge_pressure = 1e5 + channel.pressure_drop_Pa*(1-grid.centres_m[3,mesh.thermal_cells[f.element]]/length_m)
        push!(pressure_faces,(f.element,f.axis,f.side,gauge_pressure))
    end
    wall = P.evaluate_wall_fea(mesh, thermal, P.ElasticMaterial(2.0e11,.30; expansion_per_K=1.15e-5,yield_Pa=4e8);
        reference_temperature_K=650., dirichlet=anchors, pressure_faces,
        pressure_directions=[p[4]-1e5 for p in pressure_faces])
    if search
        T=thermal.temperature_K
        log_velocity_rhs=2 .* dissipation.heat_W
        inlet_rhs=zeros(length(T))
        for (i,j,m,c) in flow
            log_velocity_rhs[i]-=m*c*T[i];log_velocity_rhs[j]+=m*c*T[i]
        end
        for (i,m,c,Tin) in inflow
            log_velocity_rhs[i]+=m*c*Tin;inlet_rhs[i]+=m*c
        end
        for (i,m,c) in outflow
            log_velocity_rhs[i]-=m*c*T[i]
        end
        solid=findall(material);hot=solid[argmax(T[solid])];cold=solid[argmin(T[solid])]
        upper=max(0.,(T[hot]-810.0)/200);lower=max(0.,(630.0-T[cold])/200)
        stress=max(0.,wall.peak_von_mises_Pa/3.8e8-1)
        gradient=zeros(length(T));gradient[hot]+=2upper/200;gradient[cold]-=2lower/200
        pressure_gradient=0.
        if stress>0
            adjoint=P.coupled_heat_stress_adjoint(wall)
            gradient .+= (2stress/3.8e8).*adjoint.temperature_weights_Pa_K
            pressure_gradient=(2stress/3.8e8)*dot(adjoint.mechanical.adjoint,wall.external_force_direction)
        end
        lambda=P.thermal_adjoint(thermal,gradient).adjoint
        return (;loss=upper^2+lower^2+stress^2,
            gradient=[dot(lambda,log_velocity_rhs)+pressure_gradient,40dot(lambda,inlet_rhs)])
    end
    sweep_width = first(coils).radius_m * support_ratio
    sweep = P.swept_winding_mesh(first(coils); core_cells=2resolution, support_layers=resolution, support_half_width_m=sweep_width)
    support = merge(coil_design.g["magnet_engineering"], Dict("support_section_m2" => sweep.support_area_m2))
    support_material=P.ElasticMaterial(2e11,.30; expansion_per_K=1.2e-5,yield_Pa=7e8)
    # The attached pads are on a co-cooled steel frame referenced to the winding centroid.
    # Their prescribed free contraction relaxes cooldown strain while their three
    # components remain restrained under Lorentz loading.
    datum=vec(sum(first(coils).vertices_m;dims=2))/size(first(coils).vertices_m,2)
    cooling=benchmark_j_cooling(coil_design,refrigerator,fraction)
    contraction=support_material.expansion_per_K*(cooling.cold_temperature_K-300.)
    interval=max(1,size(first(coils).vertices_m,2)÷4)
    cold_frame=(point,station,node)->mod(station-1,interval)==0 ?
        Tuple(i=>contraction*(point[i]-datum[i]) for i in 1:3) : ()
    magnet = P.evaluate_winding_fea(sweep, coils,
        P.ElasticMaterial(8e10,.29; expansion_per_K=9e-6,yield_Pa=6e8),support_material;
        assembly_temperature_K=300., operating_temperature_K=cooling.cold_temperature_K,
        anchor=cold_frame,
        mainline_design=support, mainline_build=coil_design.magnet.build)
    heat_capacity=channel.mass_flow_kg_s*cp
    out_T = inlet_K + thermal.outlet_enthalpy_rise_W/heat_capacity
    cycle = benchmark_j_cycle(thermal.outlet_enthalpy_rise_W,heat_capacity,inlet_K)
    boundary=Dict("status"=>thermal.balance.status,"relative_defect"=>thermal.balance.relative_defect,
        "operating_regime"=>"steady","scope"=>"Benchmark I/H imposed-load plant boundary")
    electric = P.plant_power_balance([cycle], nothing; auxiliary_deposited_W=edge["auxiliary_MW"]*1e6*fraction,
        wall_plug_efficiency=.5, hydraulic_power_W=channel.hydraulic_power_W, pump_efficiency=.75,
        coil_nuclear_heat_W=irradiation["winding_heat_W"]*fraction, cooling...,
        tritium_processing_W=1e4fraction, vacuum_W=2e4fraction, utilities_W=4e4fraction,operating_evidence=boundary)
    fuel = P.tritium_startup_inventory(P.TritiumFuelCycle(; burn_atoms_s=irradiation["source_rate_s"], TBR=irradiation["TBR"],
        burn_fraction=.02, residence_s=(.1,600.,1800.,processing_s), permeation_s_inv=(1e-8,1e-8,1e-8,1e-8,1e-8));
        horizon_s=31_557_600.)
    Dict{String,Any}("controls"=>collect(controls), "fine"=>fine, "topology"=>irradiation["topology"],
        "refrigerator"=>refrigerator,"engine_sink_K"=>295.,
        "cooling"=>Dict(string(k)=>v for (k,v) in pairs(cooling)),
        "coil_nuclear_heat_W"=>irradiation["winding_heat_W"]*fraction,
        "refrigeration_W"=>electric.loads["cryogenic_refrigeration"],
        "irradiation_mesh_sha256"=>irradiation["geometry_sha256"], "grid_cells"=>length(grid.volumes_m3),
        "wall_FEA_elements"=>size(mesh.mesh.cells,2), "winding_FEA_elements"=>size(sweep.mesh.cells,2),
        "outlet_K"=>out_T, "peak_steel_K"=>maximum(solid_T), "minimum_steel_K"=>minimum(solid_T),
        "temperature_margin"=>min(minimum(solid_T)-623.15,823.15-maximum(solid_T))/200., "pump_W"=>channel.hydraulic_power_W,
        "nuclear_heat_W"=>warm, "surface_heat_W"=>surface.total_power_W, "surface_exposed_face_fraction"=>exposed_face_fraction,
        "wall_peak_von_mises_Pa"=>wall.peak_von_mises_Pa,
        "support_peak_von_mises_Pa"=>magnet.support_peak_von_mises_Pa, "winding_strain_peak"=>magnet.winding_elastic_strain_peak,
        "worst_FEA_margin"=>min(wall.worst_yield_margin, magnet.support_yield_margin, magnet.strain_margin/.004),
        "coolant_heat_W"=>thermal.outlet_enthalpy_rise_W, "start_tritium_kg"=>fuel.startup_inventory_kg,
        "doubling_time_s"=>something(fuel.doubling_time_s,"not_reached"), "gross_electric_W"=>electric.gross_electric_W,
        "recirculating_electric_W"=>electric.recirculating_electric_W, "Q_eng_diagnostic"=>electric.diagnostic_Q_eng,
        "Q_eng_status"=>electric.Q_eng["status"],"plant_boundary"=>boundary,"thermal_relative_defect"=>thermal.balance.relative_defect,
        "electric_relative_defect"=>electric.balance.relative_defect, "wall_force_defect"=>wall.net_force_relative_defect,
        "support_force_defect"=>magnet.net_force_relative_defect,"magnetic_support_stress_Pa"=>magnet.magnetic_support_peak_von_mises_Pa,
        "support_condition"=>"rigid attachment to a co-contracting cold steel frame",
        "coolant_heat_capacity_W_K"=>heat_capacity,"irradiated_wall_fraction"=>fraction,
        "structural_property_range_qualified"=>maximum(solid_T)<=823.15,
        "whole_reactor_boundary"=>false)
end

function benchmark_j_optimize(coil, irradiation, edge, initial)
    controls=collect(initial)
    x=[log(controls[1]), (controls[4]-625)/40]
    lo=[log(.8),(585-625)/40];hi=[log(8.),(655-625)/40]
    function evaluate(z)
        trial=copy(controls)
        trial[1]=exp(z[1]);trial[4]=625+40z[2]
        trial,benchmark_j_sector(coil,irradiation,edge,trial;search=true)
    end
    controls,result=evaluate(x)
    steps=0
    for _ in 1:7
        norm(result.gradient)<1e-8 && break
        xtrial=clamp.(x .- 0.35 .* result.gradient ./ norm(result.gradient),lo,hi)
        accepted=false
        for _ in 1:4
            trial,evidence=evaluate(xtrial)
            if evidence.loss<result.loss
                x=xtrial;controls=trial;result=evidence;steps+=1;accepted=true
                break
            end
            xtrial=(xtrial+x)/2
        end
        accepted || break
    end
    # The fixed-property heat equations with a uniform inlet have an exact
    # common-temperature translation under the imposed heat load. Use the
    # refined temperature probe to select the inlet, then re-solve both levels.
    cold,hot=benchmark_j_sector(coil,irradiation,edge,controls;fine=true,temperatures_only=true)
    min_inlet=max(585.,controls[4]+624.15-cold)
    max_inlet=min(655.,controls[4]+822.15-hot)
    min_inlet<=max_inlet && (controls[4]=clamp(controls[4],min_inlet,max_inlet))
    (;controls,steps,loss=result.loss)
end

function benchmark_j_cold_factor(coarse,fine)
    mode=fine["refrigerator"]
    c=fine["cooling"]
    mode in ("legacy_295","magnet_rated_v1") && coarse["refrigerator"]==mode && coarse["cooling"]==c &&
        coarse["engine_sink_K"]==fine["engine_sink_K"]==295. &&
        0<coarse["irradiated_wall_fraction"]==fine["irradiated_wall_fraction"]<1 &&
        coarse["coil_nuclear_heat_W"]==fine["coil_nuclear_heat_W"]>=0 ||
        throw(ArgumentError("different Benchmark J refrigerator or coupon loads"))
    T=c["cold_temperature_K"];H=c["ambient_temperature_K"];eta=c["cryogenic_second_law_efficiency"]
    all(N.FusionConceptStage01.card_number,values(c)) && 0<T<H && H>=295 && 0<eta<1 &&
        c["cold_static_heat_W"]>=c["lead_electric_W"]>=0 &&
        (mode!="legacy_295" || (T,H,eta)==(4.5,295.,.25)) || throw(ArgumentError("invalid J cold boundary"))
    factor=(H/T-1)/eta
    demand=factor*(c["cold_static_heat_W"]+fine["coil_nuclear_heat_W"])
    all(isapprox(row["refrigeration_W"],demand;rtol=1e-12,atol=0.) for row in (coarse,fine)) ||
        throw(ArgumentError("J refrigerator meter differs from thermal load"))
    factor
end

function benchmark_j_gain_bound(coarse,fine,irradiation,edge)
    e=N.FusionConceptStage01.Types.SI_ELEMENTARY_CHARGE_C
    fraction=fine["irradiated_wall_fraction"]
    heat=3:4
    total_nuclear_upper=(sum(irradiation["source_observables"][heat])+
        3sum(irradiation["source_observable_standard_errors"][heat])+irradiation["nuclear_data_uncertainty_eV"])*
        irradiation["source_rate_s"]*e
    # The measured pointwise upper envelope also bounds the volume integral within its declared scope.
    coil_upper=min(total_nuclear_upper,irradiation["pointwise_winding_heat_upper_W_m3"]*
        sum(irradiation["mapped_response"]["winding_volume_m3"]))
    hcr=coarse["coolant_heat_W"];hfi=fine["coolant_heat_W"]
    thermal_grid_band=abs(hcr-hfi)
    surface_scale=edge["target_grid_band_MW_m2"]/edge["q_target_MW_m2"]
    surface_low=min(coarse["surface_heat_W"],fine["surface_heat_W"])*max(0.,1-surface_scale)
    surface_high=max(coarse["surface_heat_W"],fine["surface_heat_W"])*(1+surface_scale)
    pump_low=min(coarse["pump_W"],fine["pump_W"]);pump_high=max(coarse["pump_W"],fine["pump_W"])
    heat_low=max(0.,surface_low+pump_low-thermal_grid_band)
    heat_high=max(hcr,hfi,surface_high+pump_high+fraction*total_nuclear_upper+thermal_grid_band)
    capacity=max(coarse["coolant_heat_capacity_W_K"],fine["coolant_heat_capacity_W_K"])
    inlet=fine["controls"][4]
    lower_cycle=heat_low>0 ? benchmark_j_cycle(heat_low,capacity,inlet) : nothing
    gross_low=lower_cycle!==nothing && lower_cycle.feasible ? lower_cycle.gross_electric_W : 0.
    # Account for cold nuclear heat and all declared auxiliary and hydraulic services at the adverse bounds.
    cryo_factor=benchmark_j_cold_factor(coarse,fine)
    fine["coil_nuclear_heat_W"]==fraction*irradiation["winding_heat_W"] || error("J irradiation load differs")
    for row in (coarse,fine)
        expected=7e4fraction+2e6fraction*edge["auxiliary_MW"]+row["pump_W"]/.75+
            row["refrigeration_W"]+row["cooling"]["lead_electric_W"]
        isapprox(row["recirculating_electric_W"],expected;rtol=1e-12,atol=0.) || error("J electric services differ")
    end
    recirc_low=max(7e4fraction,min(coarse["recirculating_electric_W"],fine["recirculating_electric_W"])-
        2e6fraction*edge["auxiliary_grid_band_MW"]-cryo_factor*fraction*irradiation["winding_heat_W"]-
        abs(pump_high-pump_low)/.75)
    recirc_high=max(coarse["recirculating_electric_W"],fine["recirculating_electric_W"])+
        2e6fraction*edge["auxiliary_grid_band_MW"]+cryo_factor*fraction*max(0.,coil_upper-irradiation["winding_heat_W"])+
        abs(pump_high-pump_low)/.75
    interval=P.plant_electric_interval([(gross_low,heat_high)],[(recirc_low,recirc_high)])
    Dict("scope"=>"steady coupon plant boundary under imposed Benchmark I/H loads",
        "refrigeration_ratio"=>cryo_factor,"gross_interval_W"=>collect(interval.gross_electric_interval_W),"recirculating_interval_W"=>collect(interval.recirculating_interval_W),
        "Q_eng_lower"=>interval.Q_eng_lower,"Q_eng_upper"=>interval.Q_eng_upper,
        "lower_cycle_feasible"=>lower_cycle!==nothing && lower_cycle.feasible,
        "wall_nuclear_heat_lower_W"=>0.,"total_nuclear_upper_W"=>total_nuclear_upper,"winding_nuclear_upper_W"=>coil_upper,
        "thermal_grid_band_W"=>thermal_grid_band,"edge_flux_band_MW_m2"=>edge["target_grid_band_MW_m2"],
        "edge_auxiliary_band_MW"=>edge["auxiliary_grid_band_MW"],"adverse_cycle_inlet_heat_W"=>heat_low)
end

function benchmark_j_qualified(fine)
    fine["minimum_steel_K"]>=623.15 && fine["peak_steel_K"]<=823.15 &&
        fine["wall_peak_von_mises_Pa"]<=4e8 && fine["support_peak_von_mises_Pa"]<=7e8 &&
        fine["winding_strain_peak"]<=.004 && fine["thermal_relative_defect"]<1e-12 &&
        fine["electric_relative_defect"]<1e-6 && fine["wall_force_defect"]<1e-6 && fine["support_force_defect"]<1e-6 &&
        isfinite(fine["Q_eng_lower"])
end

function benchmark_j_front(rows)
    front=Int[]
    for topology in ("toroidal","cylindrical")
        accepted=findall(r->r["fine"]["topology"]==topology && benchmark_j_qualified(r["fine"]),rows)
        append!(front,accepted[N.benchmark_i_front(rows[accepted])])
    end
    sort!(front)
end

function benchmark_j(irradiation, edge;refrigerator="legacy_295")
    refrigerator in ("legacy_295","magnet_rated_v1") || throw(ArgumentError("unknown J refrigerator"))
    # Mesh branches propose physical channel/support dimensions; the discrete adjoints tune coolant flow and inlet.
    controls = [(3.2,.006,.002,605.,1.7,650.),(3.4,.007,.002,610.,1.8,850.),
        (3.5,.008,.0025,610.,1.9,1100.),(3.0,.009,.002,620.,2.0,1300.),
        (4.0,.010,.0025,610.,2.1,1500.),(4.8,.012,.003,605.,2.2,1800.)]
    cases=benchmark_j_irradiation_cases(irradiation)
    rows = Dict{String,Any}[]; failures = Dict{String,Any}[]
    for topology in ("toroidal","cylindrical")
        haskey(cases,topology) || continue
        i=cases[topology]["audit_index"]
        irradiation_row = irradiation["independent_audits"][i]
        coil_design=N.benchmark_i_geometry(topology,irradiation_row["variables"];fine=irradiation_row["fine_geometry"])
        coil_design.assembly.geometry_sha256==cases[topology]["geometry_sha256"] || error("irradiation mesh identity differs")
        for x in controls
            try
                tuned=benchmark_j_optimize(coil_design,irradiation_row,edge,x)
                coarse = benchmark_j_sector(coil_design, irradiation_row, edge, tuned.controls;refrigerator)
                fine = benchmark_j_sector(coil_design, irradiation_row, edge, tuned.controls; fine=true,refrigerator)
                bound=benchmark_j_gain_bound(coarse,fine,irradiation_row,edge)
                fine["Q_eng_lower"]=bound["Q_eng_lower"]
                stress = ["wall_peak_von_mises_Pa", "support_peak_von_mises_Pa", "winding_strain_peak"]
                delta = maximum(abs(coarse[k]-fine[k])/max(abs(fine[k]),floatmin(Float64)) for k in stress)
                objectives = [fine["Q_eng_lower"], fine["worst_FEA_margin"], fine["temperature_margin"],
                    -fine["start_tritium_kg"], -delta]
                push!(rows, Dict("coarse"=>coarse, "fine"=>fine, "fea_grid_relative_change"=>delta, "objectives"=>objectives,
                    "irradiation_audit_index"=>i,"power_bound"=>bound,"adjoint_steps"=>tuned.steps,"coarse_search_loss"=>tuned.loss))
            catch err
                err isa InterruptException && rethrow()
                push!(failures, Dict("topology"=>topology, "controls"=>collect(x), "reason"=>sprint(showerror,err)))
            end
            println("Benchmark J $topology completed control ", x); flush(stdout)
        end
    end
    front=benchmark_j_front(rows)
    Dict("refrigerator"=>refrigerator,"rows"=>rows, "failures"=>failures, "diagnostic_front_indices"=>N.benchmark_i_front(rows),
        "acceptance_front_indices"=>front,
        "irradiation_cases"=>cases,"missing_irradiation_topologies"=>setdiff(["toroidal","cylindrical"],keys(cases)),
        "whole_gamma2_validated"=>length(front)>=3 && length(Set(rows[i]["fine"]["topology"] for i in front))==2,
        "full_physics_verified_net_gain"=>false,
        "limitations"=>["first-wall coupon uses the measured regional nuclear load per uncut wall footprint", "H load envelope and irradiation are independent supports",
            "steady imposed-load coupon plant boundary without whole-reactor steady equilibrium or DEC credit",
            "cold support frame represented by prescribed steel contraction; interface contact is outside the model",
            "the regional neutron and measured grid bands are model-conditional; no simultaneous statistical coverage is claimed"])
end

if abspath(PROGRAM_FILE) == @__FILE__
    haskey(ENV,"LSB_JOBID") || error("Benchmark J belongs on an allocated CPU node")
    2 <= length(ARGS) <= 3 || error("usage: run_l5_gamma2.jl GAMMA1_ORACLE EDGE_GRID_RECEIPT [OUTPUT]")
    BLAS.set_num_threads(1)
    inputs=load_benchmark_j_inputs(ARGS[1],ARGS[2])
    result=benchmark_j(inputs.irradiation,inputs.edge;refrigerator=get(ENV,"L5_BENCHMARK_J_REFRIGERATOR","legacy_295"))
    payload = merge(result, Dict("schema"=>GAMMA2_SCHEMA, "julia_version"=>string(VERSION),
        "source_sha256"=>N.experiment_source_hashes(GAMMA1_ROOT,GAMMA2_CODE),
        "irradiation_receipt_payload_sha256"=>inputs.irradiation_sha256,
        "edge_receipt_payload_sha256"=>inputs.edge_sha256,"coarser_edge_payload_sha256"=>inputs.edge_level_sha256))
    println(N.write_experiment_receipt(length(ARGS)==3 ? ARGS[3] : GAMMA2_OUT,payload))
end
