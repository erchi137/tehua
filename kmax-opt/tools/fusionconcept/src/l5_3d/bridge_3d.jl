const FUSION = FusionConceptStage01
import TOML
const REDUCED_PHYSICS_GAPS = ("6D kinetic coupling","microturbulent transport","tritium breeding and fuel cycle")

function audit_3d_trajectory(run)
    g = run.model.grid
    initial,final = M.inventory(run.initial,g),M.inventory(run.final,g)
    l = run.ledger.exchange
    changes = (Dict("wall_mass"=>l.mass),
        Dict("wall_axial_stress"=>l.axial_momentum,"coil_axial_impulse"=>run.ledger.coil_force_Ns[3]),
        Dict("wall_torque"=>l.angular_momentum,"coil_angular_impulse"=>run.ledger.coil_torque_Nms),
        Dict("boundary_fluid"=>l.fluid_energy,"boundary_poynting"=>l.poynting,
            "boundary_heat"=>-l.wall_heat,"bremsstrahlung"=>-l.radiation))
    # Gross drive is reported below. It is already in the signed Poynting term.
    units = ("kg","kg*m/s","kg*m^2/s","J")
    rows = ntuple(4) do i
        T = FUSION.Types.TypedPhysicalType(FUSION.Types.parse_si_unit(units[i]),FUSION.Types.FieldShape())
        typed(x) = FUSION.TypedPhysicalValue(x,T)
        terms = Dict(name=>typed(value) for (name,value) in changes[i])
        scale = max(initial.scale[i],final.scale[i],sum(abs,values(changes[i])),eps())
        FUSION.independent_balance(typed(initial.total[i]),typed(final.total[i]),terms;
            required=collect(keys(changes[i])),scale,tolerance=1e-6)
    end
    floor_energy = l.numerical_floor_injection_J
    error = maximum(row.relative_defect for row in rows)
    (;passed=error < 1e-6 && floor_energy == 0.0,max_relative_error=error,
        mass=rows[1],axial_momentum=rows[2],angular_momentum=rows[3],total_energy=rows[4],
        gross_electric_drive_J=l.drive_input,numerical_floor_injection_J=floor_energy,
        coil_impulse_Ns=run.ledger.coil_force_Ns,coil_angular_impulse_Nms=run.ledger.coil_torque_Nms,
        full_physics_verified_net_gain=false,physics_gaps=REDUCED_PHYSICS_GAPS)
end

struct FrozenPerturbation3D
    grid::CylindricalGrid
    cartesian::NTuple{3,Array{Float64,3}}
    axis::Vector{NTuple{3,Float64}}
end

function FrozenPerturbation3D(g,f)
    values = ntuple(_ -> zeros(g.cells),Val(3))
    @inbounds for k in 1:g.cells[3]
        s,c = sincos((k-0.5)*g.dφ)
        for j in 1:g.cells[2], i in 1:g.cells[1]
            br,bz,bφ = cell_field_3d(f,g,i,j,k)
            values[1][i,j,k] = c*br-s*bφ
            values[2][i,j,k] = s*br+c*bφ
            values[3][i,j,k] = bz
        end
    end
    axis = [ntuple(d -> sum(@view values[d][1,j,:])/g.cells[3],Val(3)) for j in 1:g.cells[2]]
    FrozenPerturbation3D(g,values,axis)
end

@inline function interpolation_segment(t,n)
    s = clamp(t,1.0,Float64(n))
    i = floor(Int,s)
    i,min(i+1,n),s-i
end

@inline blend(x,y,t) = (1-t)*x+t*y

@inline function perturbation_corner(f,i,j,k,kp,t)
    ntuple(d -> blend(f.cartesian[d][i,j,k],f.cartesian[d][i,j,kp],t),Val(3))
end

function (f::FrozenPerturbation3D)(x)
    g = f.grid
    r = hypot(x[1],x[2])
    φ = mod(atan(x[2],x[1]),2π)
    kl = floor(Int,φ/g.dφ+0.5)
    k = mod1(kl,g.cells[3])
    kp = next_periodic(k,g.cells[3])
    θ = φ/g.dφ+0.5-kl
    j,jp,y = interpolation_segment(1+(x[3]-g.z[1])/g.dz,g.cells[2])
    i,ip,t = interpolation_segment(1+(r-g.r[1])/g.dr,g.cells[1])
    lower = perturbation_corner(f,i,j,k,kp,θ)
    upper = perturbation_corner(f,i,jp,k,kp,θ)
    if r < g.r[1] && iszero(g.rf[1])
        axis_fraction = r/g.r[1]
        axis_low = f.axis[j]
        axis_high = f.axis[jp]
        return ntuple(d -> blend(blend(axis_low[d],lower[d],axis_fraction),blend(axis_high[d],upper[d],axis_fraction),y),Val(3))
    end
    outer_low = perturbation_corner(f,ip,j,k,kp,θ)
    outer_high = perturbation_corner(f,ip,jp,k,kp,θ)
    ntuple(d -> blend(blend(lower[d],outer_low[d],t),blend(upper[d],outer_high[d],t),y),Val(3))
end

function boris_finite_beta(case,run;seed=401307,particles=96)
    species = L5Alpha.ALPHA_3P5MEV
    launches = L5Alpha.sample_particles(seed,species,
        L5Alpha.CylinderRegion(case.core_radius,case.core_half_length),particles)
    independent_vacuum = L5Alpha.boris_field(run.wires)
    deformation = FrozenPerturbation3D(run.model.grid,run.final.field)
    total = point -> biot_add(independent_vacuum(point),deformation(point))
    duration = 3case.radius/L5Alpha.particle_speed(species)
    vac = L5Alpha.validate_boris(independent_vacuum,species,launches,case.region;dt=duration/384,steps=384)
    coupled = L5Alpha.validate_boris(total,species,launches,case.region;dt=duration/384,steps=384)
    passed = all((vac,coupled)) do x
        x.coarse.unresolved == x.fine.unresolved == 0 && x.fine.max_energy_drift < 1e-10 &&
            x.coarse.max_gyro_step < 0.2 && x.absolute_difference <= 0.05
    end
    disagreements = count(i -> vac.fine.outcomes[i] != coupled.fine.outcomes[i],eachindex(launches))
    (;passed,seed,particles,window_s=duration,vacuum=L5Alpha.boris_receipt(vac),
        finite_beta=L5Alpha.boris_receipt(coupled),retention_difference=coupled.fine.retention-vac.fine.retention,
        paired_field_disagreements=disagreements,field_time_model="final-time frozen magnetic snapshot")
end

function engineering_3d(case,wires)
    audit = L5Alpha.mainline_audit(wires,case.region;evaluate_concept=false)
    field = audit["field"]
    verified = field["status"] == "met" && field["native_roundtrip_exact"] === true
    (;passed=verified && audit["engineering"]["native_paths_m_exact"],
        qualified=isempty(audit["engineering_violations"]),audit)
end

function oracle_c_values(run,orbits)
    final,first = run.metrics,run.initial_metrics
    (; compression=final.core_mass_kg/first.core_mass_kg,
       thermal_retention=final.sustained_heat_J/first.core_heat_J,
       core_beta=final.core_beta,induced_to_vacuum=final.perturbation_to_background,
       alpha_loss_delta=-orbits.retention_difference,alpha_retention=orbits.finite_beta["fine"]["retention_fraction"])
end

function oracle_d_values(comparison)
    (; compression=comparison.core_mass_retention,thermal_retention=comparison.core_retention,
        instability_margin=1-inv(comparison.suppression),
        uncontrolled_modal_growth=comparison.uncontrolled_growth,controlled_modal_growth=comparison.controlled_growth)
end

function oracle_pair(input,coarse,fine)
    widths = (;(key=>abs(coarse[key]-fine[key]) for key in keys(coarse))...)
    (;input,coarse,fine,discretization_error_band=widths)
end

function oracle_c_row(case,row)
    t = row.trial
    c = oracle_c_values(t.final,boris_finite_beta(case,t.final))
    f = oracle_c_values(row.refined,row.boris)
    oracle_pair((;benchmark="C",cells=case.cells,steps=case.steps,physical_window_s=case.duration,
        order=t.start.layout.order,segments=t.start.layout.segments,coils=t.start.layout.coil_count,
        controls=t.parameters),c,f)
end

function oracle_d_row(case,row)
    t = row.trial
    layout = t.start.layout
    oracle_pair((;benchmark="D",cells=case.cells,steps=case.steps,physical_window_s=case.duration,
        controller=D_COIL_CONTRACT,image_pairs=t.run.field.image_pairs,
        seed_amplitude=case.seed_amplitude,order=layout.order,segments=layout.segments,
        coils=layout.coil_count,controls=t.parameters),
        oracle_d_values(row.coarse),oracle_d_values(row.refined.comparison))
end

function export_3d_oracle(path,case_c,study_c,case_d,study_d)
    workloads = [fill(:C,length(study_c.front));fill(:D,length(study_d.front))]
    indices = [study_c.front;study_d.front]
    rows = Vector{NamedTuple}(undef,length(workloads))
    Threads.@threads for j in eachindex(workloads)
        i = indices[j]
        rows[j] = workloads[j] == :C ? oracle_c_row(case_c,study_c.rows[i]) : oracle_d_row(case_d,study_d.rows[i])
    end
    payload = (;schema="fusionconcept_l5_alpha2b_mhd3d_oracle_v1",julia_version=string(VERSION),
        rows,full_physics_verified_net_gain=false,physics_gaps=REDUCED_PHYSICS_GAPS)
    M.write_mhd_receipt(path,(;payload,sha256=M.payload_sha256(payload)))
end

function recompute_oracle_coarse(input)
    cells = Tuple(Int.(input["cells"]))
    if input["benchmark"] == "C"
        case = benchmark_c_case(;cells)
        layout = L5Alpha.FourierLayout(input["order"],input["segments"],input["coils"])
        run = c_trajectory(case,layout,Float64.(input["controls"]))
        values = oracle_c_values(run,boris_finite_beta(case,run))
    elseif input["benchmark"] == "D"
        case = benchmark_d_case(;cells)
        input["controller"] == D_COIL_CONTRACT || throw(ArgumentError("D coil oracle contract mismatch"))
        input["seed_amplitude"] == case.seed_amplitude || throw(ArgumentError("D coil oracle perturbation mismatch"))
        layout = L5Alpha.FourierLayout(input["order"],input["segments"],input["coils"])
        wires = L5Alpha.windings(layout,Float64.(input["controls"]))
        run = d_trajectory(case;wires)
        input["image_pairs"] == run.field.image_pairs || throw(ArgumentError("D coil oracle image count mismatch"))
        values = oracle_d_values(d_comparison(d_trajectory(case),run))
    else
        throw(ArgumentError("unknown MHD3D oracle case"))
    end
    input["steps"] == case.steps && input["physical_window_s"] == case.duration ||
        throw(ArgumentError("MHD3D oracle window does not match its configuration"))
    values
end

function replay_3d_oracle(path)
    file = TOML.parsefile(path)
    payload = file["payload"]
    contract = payload["schema"] == "fusionconcept_l5_alpha2b_mhd3d_oracle_v1" &&
        payload["julia_version"] == string(VERSION) && payload["full_physics_verified_net_gain"] === false
    sha = file["sha256"]
    digest_matches = sha == M.payload_sha256(payload)
    if !(contract && digest_matches)
        throw(ArgumentError("MHD3D oracle contract or digest mismatch"))
    end
    rows = payload["rows"]
    results = Vector{NamedTuple}(undef,length(rows))
    Threads.@threads for j in eachindex(rows)
        row = rows[j]
        expected,fine,band = row["coarse"],row["fine"],row["discretization_error_band"]
        reconstructed = M.portable_mhd(recompute_oracle_coarse(row["input"]))
        same = reconstructed == expected
        inside = keys(reconstructed) == keys(band) && all(keys(band)) do key
            abs(reconstructed[key]-fine[key]) <= band[key]+8eps(max(abs(fine[key]),1.0))
        end
        results[j] = (;benchmark=row["input"]["benchmark"],exact_coarse_reproduction=same,
            within_refinement_band=inside,passed=same && inside)
    end
    kinds = Set(r.benchmark for r in results)
    (;passed=kinds==Set(("C","D")) && all(r -> r.passed,results),sha256=sha,rows=results,
       replay_basis="fresh coarse trajectories against coarse values and independently refined bands")
end

function export_3d_seed(path,wires,audit)
    L5Alpha.export_seed(path,wires,audit)
    imported = L5Alpha.import_seed(path)
    length(imported) == length(wires) && all(a.vertices == b.vertices && a.current == b.current &&
        a.wire_radius == b.wire_radius for (a,b) in zip(imported,wires))
end

function run_3d_bridge(output,case_c,study_c,case_d,study_d)
    c,d = study_c.representative,study_d.representative
    audits = (; c_coarse=audit_3d_trajectory(c.trial.final),c_fine=audit_3d_trajectory(c.refined),
        d_coarse=audit_3d_trajectory(d.trial.run),d_fine=audit_3d_trajectory(d.refined.controlled))
    c_seed = export_3d_seed(joinpath(output,"c_paths_m.toml"),c.trial.final.wires,c.engineering.audit)
    d_seed = export_3d_seed(joinpath(output,"d_paths_m.toml"),d.trial.run.wires,d.engineering.audit)
    seed_ok = c_seed && d_seed
    path = joinpath(output,"mhd3d_oracle_truth.toml")
    export_3d_oracle(path,case_c,study_c,case_d,study_d)
    replay = replay_3d_oracle(path)
    (;passed=all(x -> x.passed,values(audits)) && c.engineering.passed && d.engineering.passed && seed_ok && replay.passed,
        independent_balance=audits,engineering=c.engineering,d_engineering=d.engineering,
        seed_roundtrip_exact=seed_ok,d_seed_roundtrip_exact=d_seed,oracle_replay=replay,
        full_physics_verified_net_gain=false,physics_gaps=REDUCED_PHYSICS_GAPS)
end

function native_radial_clearance(case,wires)
    reference = L5Alpha.default_bridge_reference()
    g,_,_ = L5Alpha.bridge_config_geometry(wires,case.region,reference)
    geometry = L5Alpha.bridge_shell_geometry(case.region,reference["run"]["shells"])
    try
        FUSION.shell_radial_build(g,geometry,L5Alpha.bridge_curve_coils(wires)).clearance
    catch err
        err isa DomainError && occursin("intersects the radial build",err.msg) || rethrow()
        nothing
    end
end
