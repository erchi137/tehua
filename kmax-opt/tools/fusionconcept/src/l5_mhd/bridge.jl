const BRIDGE_TOLERANCE = 1e-6

function audit_trajectory(case,run)
    g = run.model.grid
    start = inventory(run.initial,g)
    reference_speed = sqrt(γ*2k_B*case.temperature/m_i)
    mass = start.total[1]
    scales = (mass,mass*reference_speed,mass*reference_speed*case.radius,start.total[4])
    units = ("kg","kg*m/s","kg*m^2/s","J")
    types = map(units) do unit
        FusionConceptStage01.Types.TypedPhysicalType(FusionConceptStage01.Types.parse_si_unit(unit),
            FusionConceptStage01.Types.FieldShape())
    end
    maxima = (0.0,0.0,0.0,0.0)
    for sample in run.balance_samples
        end_inventory,ledger = sample.inventory,sample.ledger
        # Ohmic and electron–ion exchange are internal. The diagnostic
        # reaction channel deposits no energy in this reduced system.
        changes = (Dict("wall_mass"=>ledger.mass),
            Dict("wall_axial_stress"=>ledger.axial_momentum),
            Dict("wall_torque"=>ledger.angular_momentum),
            Dict("boundary_poynting"=>ledger.poynting,"boundary_fluid"=>ledger.fluid_energy,
                "boundary_heat"=>-ledger.wall_heat,"bremsstrahlung"=>-ledger.radiation))
        maxima = ntuple(4) do a
            typed(value) = FusionConceptStage01.TypedPhysicalValue(value,types[a])
            terms = Dict(name=>typed(value) for (name,value) in changes[a])
            scale = max(scales[a],sum(abs,values(changes[a])),end_inventory.scale[a])
            result = FusionConceptStage01.independent_balance(typed(start.total[a]),
                typed(end_inventory.total[a]),terms;required=collect(keys(changes[a])),
                scale,tolerance=BRIDGE_TOLERANCE)
            max(maxima[a],result.relative_defect)
        end
    end
    floor_energy = run.ledger.numerical_floor_injection_J
    passed = !isempty(run.balance_samples) && maximum(maxima) < BRIDGE_TOLERANCE && floor_energy == 0.0
    (;passed,full_physics_verified_net_gain=false,windows=length(run.balance_samples),units,
        mass=maxima[1],axial_momentum=maxima[2],angular_momentum=maxima[3],energy=maxima[4],
        numerical_floor_injection_J=floor_energy,
        scope="finite-window Nφ=1 resistive MHD, without 3D stability or kinetic transport certification")
end

portable_mhd(x::NamedTuple) = Dict(string(k)=>portable_mhd(v) for (k,v) in pairs(x))
portable_mhd(x::AbstractDict) = Dict(string(k)=>portable_mhd(v) for (k,v) in x)
portable_mhd(x::Tuple) = [portable_mhd(v) for v in x]
portable_mhd(x::AbstractVector) = [portable_mhd(v) for v in x]
portable_mhd(x::Symbol) = string(x)
portable_mhd(::Nothing) = "not_available"
portable_mhd(x) = x

function canonical_toml_bytes(x)
    # In Julia 1.10 SHA.update! checks aliasing for every 64-byte block.
    # For a String's CodeUnits this can rehash the entire immutable string
    # on every check. Keep the identical TOML in an owned byte vector.
    io=IOBuffer()
    TOML.print(io,portable_mhd(x);sorted=true)
    take!(io)
end
canonical_toml(x) = String(canonical_toml_bytes(x))
payload_sha256(x) = bytes2hex(sha256(canonical_toml_bytes(x)))

function write_mhd_receipt(path,payload)
    body = canonical_toml(payload)
    has_machine_path(body) && throw(ArgumentError("MHD receipt contains a machine path"))
    open(path,"w") do io
        write(io,body)
    end
    path
end

has_machine_path(body) = occursin(r"(?im)\b[A-Z]:[\\/]|(?:^|[\s\x22\x27])\\\\[^\s]+|(?:^|[\s\x22\x27])/(?:[^/\s:]+/)+[^\s:]+",body)

function oracle_metrics(case,run)
    metrics = spectrum_metrics(case,run)
    (;core_heat_J=metrics.sustained_heat_J,compression=metrics.compression,
        closed_flux=case.kind == :A ? metrics.topology.closed_flux_fraction : 0.0,
        core_beta=metrics.core_beta,efficiency=metrics.efficiency,
        ohmic_fraction=metrics.drive_J > 0 ? metrics.ohmic_J/metrics.drive_J : 0.0,
        drive_J=metrics.drive_J,fusion_J=metrics.fusion_J,
        confinement_observation_window_s=case.duration)
end

function oracle_row(case,coeff)
    coarse = benchmark_trajectory(case,coeff)
    refined = benchmark_trajectory(case,coeff;refinement=2)
    lower,upper = oracle_metrics(case,coarse),oracle_metrics(case,refined)
    bands = (; (key => abs(lower[key]-upper[key]) for key in keys(lower))...)
    (;benchmark=case.kind,coefficients_V_m=coeff,bias_field_T=case.bias,duration_s=case.duration,
        refined=upper,absolute_discretization_band=bands)
end

function export_oracle(path,cases,results)
    rows = NamedTuple[]
    for (case,result) in zip(cases,results)
        accepted = filter(x -> x["passed"],result["trials"])
        isempty(accepted) && throw(ArgumentError("oracle requires both qualified benchmarks"))
        representative = first(accepted)
        for scale in (0.8,0.9,1.0)
            push!(rows,oracle_row(case,scale.*Float64.(representative["coefficients"])))
        end
    end
    payload = (schema="fusionconcept_l5_alpha2a_mhd_oracle_v1",julia_version=string(VERSION),
        full_physics_verified_net_gain=false,rows)
    write_mhd_receipt(path,(payload=payload,sha256=payload_sha256(payload)))
end

function replay_oracle(path,cases)
    file = TOML.parsefile(path)
    payload = file["payload"]
    payload["schema"] == "fusionconcept_l5_alpha2a_mhd_oracle_v1" &&
        payload["julia_version"] == string(VERSION) &&
        payload["full_physics_verified_net_gain"] === false ||
        throw(ArgumentError("oracle replay contract mismatch"))
    file["sha256"] == payload_sha256(payload) || throw(ArgumentError("oracle checksum mismatch"))
    rows = payload["rows"]
    length(rows) >= 2 || throw(ArgumentError("oracle has no parameter scan"))
    for expected in rows
        case = only(filter(x -> string(x.kind) == expected["benchmark"],cases))
        actual = portable_mhd(oracle_row(case,Float64.(expected["coefficients_V_m"])))
        expected == actual || return false
    end
    true
end
