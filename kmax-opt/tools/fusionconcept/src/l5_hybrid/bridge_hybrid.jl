const ORACLE_SCHEMA = "fusionconcept_l5_beta1_hybrid_oracle_v1"

"""Audit explicit signed transfers with the owning mainline accounting API."""
function independent_hybrid_balance(initial,final,ledger)
    l = ledger.fluid.exchange
    coil = map(+,ledger.external_impulse,ledger.fluid.coil_force_Ns)
    torque = ledger.external_torque+ledger.fluid.coil_torque_Nms
    terms = (Dict("fluid_boundary_mass"=>l.mass,"absorbed_marker_mass"=>-ledger.wall[1]),
        Dict("fluid_boundary_axial_stress"=>l.axial_momentum,"external_coil_axial_impulse"=>coil[3],
            "absorbed_marker_axial_momentum"=>-ledger.wall[2]),
        Dict("fluid_boundary_torque"=>l.angular_momentum,"external_coil_angular_impulse"=>torque,
            "absorbed_marker_angular_momentum"=>-ledger.wall[3]),
        Dict("boundary_fluid"=>l.fluid_energy,"boundary_poynting"=>l.poynting,"boundary_heat"=>-l.wall_heat,
            "bremsstrahlung"=>-l.radiation,"absorbed_marker_kinetic_energy"=>-ledger.wall[4]))
    units = ("kg","kg*m/s","kg*m^2/s","J")
    quantities = ("mass","axial_momentum","angular_momentum","energy")
    receipts = ntuple(4) do i
        typ = SI.TypedPhysicalType(SI.parse_si_unit(units[i]),SI.FieldShape())
        typed(value) = FusionConceptStage01.TypedPhysicalValue(value,typ)
        selected = terms[i]
        transfers = Dict(name=>typed(value) for (name,value) in selected)
        scale = max(initial.scale[i],final.scale[i],sum(abs,values(selected)),eps())
        report = FusionConceptStage01.independent_balance(typed(initial.total[i]),typed(final.total[i]),
            transfers;required=collect(keys(selected)),scale,tolerance=1e-6)
        (;quantity=quantities[i],unit=units[i],initial=initial.total[i],final=final.total[i],
            relative_defect=report.relative_defect,transfers=selected)
    end
    maximum_error = maximum(r -> r.relative_defect,receipts)
    floor = l.numerical_floor_injection_J
    (;passed=maximum_error<1e-6 && iszero(floor),maximum_error,receipts,coil_impulse_Ns=coil,
        coil_torque_Nms=torque,numerical_floor_injection_J=floor,full_physics_verified_net_gain=false)
end

function independent_hybrid_balance(run)
    g = run.model.mhd.grid
    initial = hybrid_inventory(run.initial,run.particles,g)
    final = hybrid_inventory(run.state,run.final_particles,g)
    independent_hybrid_balance(initial,final,run.ledger)
end

function oracle_observations(run)
    m = run.metrics
    electronic = m.core_heating_e_J
    ionic = m.core_heating_i_J
    (;retention=m.retention,core_heating_e_J=electronic,core_heating_i_J=ionic,
        electron_fraction=electronic/(electronic+ionic),fast_beta=m.fast_beta,mode_growth=m.growth)
end

function oracle_inputs(case,qualified)
    t,w = qualified.trial,qualified.coarse
    layout = t.layout
    (;benchmark=string(case.kind),order=layout.order,segments=layout.segments,
        windings=layout.coil_count,coil_parameters=t.parameters,wall_parameters=t.wall,
        seed=w.seed,markers=w.markers,cells=w.model.mhd.grid.cells,steps=w.steps,
        duration_s=case.configuration.duration)
end

function oracle_row(case,qualified)
    all(run->run.model.collisions.electron_drag==STIX_LOW_SPEED,(qualified.coarse,qualified.marker,qualified.fine)) ||
        throw(ArgumentError("the beta1 Stix oracle cannot certify finite-speed drag"))
    coarse,marker,grid = map(oracle_observations,(qualified.coarse,qualified.marker,qualified.fine))
    band(x,y) = NamedTuple{keys(x)}(map((a,b) -> abs(a-b),values(x),values(y)))
    (;inputs=oracle_inputs(case,qualified),coarse,marker,grid,
        marker_error_band=band(coarse,marker),grid_error_band=band(marker,grid))
end

function export_hybrid_oracle(path,task_rows)
    rows = Vector{NamedTuple}(undef,length(task_rows))
    Threads.@threads for i in eachindex(rows)
        case,candidate = task_rows[i]
        rows[i] = oracle_row(case,candidate)
    end
    payload = (;schema=ORACLE_SCHEMA,julia_version=string(VERSION),full_physics_verified_net_gain=false,
        regime="finite-window alpha orbit and fast-ion hybrid transport",rows)
    MHD.write_mhd_receipt(path,(;payload,sha256=MHD.payload_sha256(payload)))
end

function replay_hybrid_oracle(path)
    receipt = TOML.parsefile(path)
    payload = receipt["payload"]
    sha256 = receipt["sha256"]
    payload["schema"] == ORACLE_SCHEMA && payload["julia_version"] == string(VERSION) &&
        payload["full_physics_verified_net_gain"] === false && sha256 == MHD.payload_sha256(payload) ||
        throw(ArgumentError("hybrid oracle contract or digest mismatch"))
    rows = payload["rows"]
    results = Vector{NamedTuple}(undef,length(rows))
    Threads.@threads for i in eachindex(rows)
        row = rows[i]
        input = row["inputs"]
        kind = input["benchmark"]
        case = kind == "E" ? benchmark_e_case() : kind == "F" ? benchmark_f_case() :
            throw(ArgumentError("unknown hybrid benchmark"))
        c = case.configuration
        input["steps"] == c.steps && Tuple(input["cells"]) == c.cells &&
            input["duration_s"] == c.duration && input["seed"] == case.holdout_seed &&
            input["markers"] == case.marker_count || throw(ArgumentError("hybrid oracle input mismatch"))
        layout = Orbits.FourierLayout(input["order"],input["segments"],input["windings"])
        replayed = run_hybrid_support(case,layout,Float64.(input["coil_parameters"]),Float64.(input["wall_parameters"]);
            markers=input["markers"],seed=input["seed"],pure_coil=(kind=="F"))
        observed = MHD.portable_mhd(oracle_observations(replayed))
        exact = observed == row["coarse"]
        bands_match = keys(observed) == keys(row["marker_error_band"]) == keys(row["grid_error_band"]) &&
            all(keys(observed)) do k
                row["marker_error_band"][k] == abs(row["coarse"][k]-row["marker"][k]) &&
                    row["grid_error_band"][k] == abs(row["marker"][k]-row["grid"][k]) &&
                    abs(observed[k]-row["grid"][k]) <=
                        row["marker_error_band"][k]+row["grid_error_band"][k]+8eps(abs(observed[k]))
            end
        results[i] = (;benchmark=kind,exact,bands_match,passed=exact && bands_match)
    end
    (;passed=Set(row.benchmark for row in results)==Set(("E","F")) && all(r -> r.passed,results),sha256,rows=results)
end

function run_hybrid_bridge(output,case_e,study_e,case_f,study_f)
    study_e.passed && study_f.passed || throw(ArgumentError("bridge requires qualified Pareto fronts"))
    pairs = ((case_e,first(study_e.qualified)),(case_f,first(study_f.qualified)))
    evidence = map(pairs) do (case,r)
        balances = map(independent_hybrid_balance,(r.coarse,r.marker,r.fine))
        audit = native_hardware(r.fine.wires,case.configuration)
        path = joinpath(output,lowercase(string(case.kind))*"_paths_m.toml")
        wire_exact = MHD3D.export_3d_seed(path,r.fine.wires,audit.result)
        (;passed=audit.passed && wire_exact && all(x -> x.passed,balances),balances,
            engineering=audit,paths_m_roundtrip=wire_exact)
    end
    oracle_path = joinpath(output,"hybrid_alpha_oracle_truth.toml")
    export_hybrid_oracle(oracle_path,pairs)
    replay = replay_hybrid_oracle(oracle_path)
    (;passed=all(row -> row.passed,evidence) && replay.passed,benchmark_e=evidence[1],benchmark_f=evidence[2],
        replay,full_physics_verified_net_gain=false)
end
