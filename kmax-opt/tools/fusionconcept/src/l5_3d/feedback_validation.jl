function feedback_fixture()
    g = CylindricalGrid(6,5,12;rmax=0.60,zmin=-0.35,zmax=0.35,periodic_z=true)
    s = MHDState(g)
    function potential(x)
        r2 = x[1]^2+x[2]^2
        r2 == 0.0 && return (0.0,0.0,0.0)
        φ = atan(x[2],x[1])
        z = 2π*(x[3]-g.zf[1])/(g.zf[end]-g.zf[1])
        wave,transverse = 0.0,0.0
        for (a,(m,n)) in enumerate(WALL_MODES_3D)
            wave += cos(m*z+n*φ+0.31a)/a
            transverse += sin(m*z+n*φ-0.29a)/a
        end
        toroidal = 0.015r2*transverse
        (-x[2]*toroidal,x[1]*toroidal,0.015r2*wave)
    end
    project_potential!(s.field,EdgeVoltages(g),potential,g)
    M.initialize_fluid!(s,g,(r,z,φ) -> (2.7e-7*(1+0.01r*cos(φ)),
        (42r*cos(φ),63r*sin(φ),19r*sin(φ)),1.25e5,1.1e5))
    background = FaceFluxes(g)
    @inbounds for k in axes(background.z,3), j in axes(background.z,2), i in axes(background.z,1)
        background.z[i,j,k] = 0.011g.area_z[i]
    end
    p = TwoFluidPhysics(MHDPhysics(η_min=1e-5,η_max=1e-5,exchange=true,bremsstrahlung=true))
    wall = ThermalWall(temperature=1e5,electron_transfer=0.09,ion_transfer=0.04)
    K = 1800.0*randn(MersenneTwister(73331),WALL_GAIN_SHAPE_3D)
    (;g,s,background,p,wall,K,limit=65.0,dt=9e-8)
end

function feedback_model(fixture,K)
    d = bind_wall_drive(WallFeedback3D(K,fixture.limit),fixture.g)
    TrajectoryModel3D(fixture.g,fixture.p,fixture.wall,d,fixture.dt)
end

function feedback_step_allocation(initial,w,m::TrajectoryModel3D{D}) where {D}
    step!(initial,w,m.grid,m.physics,m.wall,m.drive,0.0,m.dt)
    @allocated step!(initial,w,m.grid,m.physics,m.wall,m.drive,m.dt,m.dt)
end

function feedback_allocation_probe()
    f = feedback_fixture()
    m = feedback_model(f,f.K)
    working = M.copy_state!(MHDState(f.g),f.s)
    feedback_step_allocation(working,MHD3DWorkspace(f.g,f.background),m)
end

function isolated_feedback_allocation()
    # Julia 1.10 counts allocations across the process. The acceptance
    # runner schedules benchmark C on the same process as this gate.
    entry = joinpath(@__DIR__,"L5MHD3D.jl")
    project = dirname(dirname(@__DIR__))
    probe = "include(ARGS[1]); print(L5MHD3D.feedback_allocation_probe())"
    command = `$(Base.julia_cmd()) --startup-file=no --threads=1 --project=$project -e $probe $entry`
    parse(Int,strip(read(command,String)))
end

function feedback_phase1()
    f = feedback_fixture()
    g = f.g
    m = feedback_model(f,f.K)
    final,l = integrate_trajectory(f.s,m,f.background,9)
    defects = balance_defects(M.inventory(f.s,g),M.inventory(final,g),l)
    divergence = M.max_divergence(final.field,g)*g.dr/
        maximum(index -> sqrt(M.norm2(M.cell_field(final.field,g,Tuple(index)...))),CartesianIndices(g.cells))
    bytes = isolated_feedback_allocation()
    inactive = feedback_model(f,zeros(WALL_GAIN_SHAPE_3D))
    dormant,dl = integrate_trajectory(f.s,inactive,f.background,9)
    baseline = TrajectoryModel3D(g,f.p,f.wall,ZeroDrive(),f.dt)
    uncontrolled,ul = integrate_trajectory(f.s,baseline,f.background,9)
    zero_gain_error = maximum(maximum(abs,x-y) for (x,y) in zip(M.state_arrays(dormant),M.state_arrays(uncontrolled)))
    zero_gain_identity = zero_gain_error == 0.0 && M.ledger_values(dl.exchange) == M.ledger_values(ul.exchange)
    floor = l.exchange.numerical_floor_injection_J
    gross = l.exchange.drive_input
    signed = l.exchange.poynting
    electric = l.peak_electric_V_m
    response = wall_response(m.drive,f.s.field,g)
    raw_envelope = sum(abs,response)
    L,R = g.zf[end]-g.zf[1],g.rf[end]
    curl_error = maximum(WALL_MODES_3D) do (axial,toroidal)
        ez,eφ = surface_curl_direction(axial,toroidal,R,L)
        kz,kφ = 2π*axial/L,toroidal/R
        max(abs(kz*ez+kφ*eφ)/hypot(kz,kφ),abs(hypot(ez,eφ)-1))
    end
    passed = maximum(defects) < 1e-10 && divergence < 1e-13 && bytes == 0 && floor == 0.0 &&
        zero_gain_identity && 0 < electric < f.limit && raw_envelope > f.limit && curl_error < 1e-14 &&
        gross > 0 && gross >= signed-8eps(gross) &&
        l.gross_radial_wall_heat_J > 0 && l.peak_radial_wall_T > 0
    report = (;passed,phase="Phase 1 closed-loop",grid=g.cells,defects,normalized_divergence_B1=divergence,
        step_allocation_bytes=bytes,numerical_floor_injection_J=floor,
        zero_gain_identity,peak_electric_envelope_V_m=electric,raw_initial_envelope_V_m=raw_envelope,
        surface_curl_direction_error=curl_error,peak_radial_wall_T=l.peak_radial_wall_T,
        gross_radial_wall_heat_J=l.gross_radial_wall_heat_J,gross_drive_input_J=gross,signed_poynting_J=signed)
    passed || error("feedback Phase 1 failed: $(report)")
    report
end

function feedback_phase2()
    f = feedback_fixture()
    g = f.g
    steps,slots = 9,3
    model = feedback_model(f,f.K)
    reference,rl = integrate_trajectory(f.s,model,f.background,steps)
    rng = MersenneTwister(9710)
    weights = FaceFluxes(g)
    foreach(a -> randn!(rng,a),face_arrays(weights))
    lp,ld = 1.0e-5,-7.0e-6
    exchange_seed = MHDLedger(0.0,0.0,0.0,0.0,lp,0.0,0.0,0.0,0.0,0.0,ld,0.0)
    ledger_seed = TwoFluidLedger(exchange_seed,(0.0,0.0,0.0),0.0,0.0,0.0,0.0)
    function measure(s,l)
        result = lp*(l.exchange.poynting-rl.exchange.poynting)+ld*(l.exchange.drive_input-rl.exchange.drive_input)
        for (x,y,w) in zip(face_arrays(s.field),face_arrays(reference.field),face_arrays(weights))
            @inbounds for i in eachindex(x)
                result += w[i]*(x[i]-y[i])
            end
        end
        result
    end
    function objective!(bar,s,l,g)
        for (dst,src) in zip(face_arrays(bar.field),face_arrays(weights))
            copyto!(dst,src)
        end
        measure(s,l),ledger_seed
    end
    replay = trajectory_adjoint(f.s,model,f.background,steps,objective!;slots)
    full = trajectory_adjoint(f.s,model,f.background,steps,objective!;full_tape=true)
    replay_error = max(maximum(abs,replay.wall_gradient-full.wall_gradient),
        maximum(maximum(abs,a-b) for (a,b) in zip(M.state_arrays(replay.initial_gradient),M.state_arrays(full.initial_gradient))))
    fd = similar(replay.wall_gradient)
    Threads.@threads for i in eachindex(fd)
        δ = 0.15
        plus,minus = copy(f.K),copy(f.K)
        plus[i] += δ
        minus[i] -= δ
        yp = measure(integrate_trajectory(f.s,feedback_model(f,plus),f.background,steps)...)
        ym = measure(integrate_trajectory(f.s,feedback_model(f,minus),f.background,steps)...)
        fd[i] = (yp-ym)/(2δ)
    end
    fd_error = maximum(abs.(replay.wall_gradient-fd)./max.(abs.(fd),abs.(replay.wall_gradient),eps()))
    report = (;passed=replay_error==0.0 && fd_error<1e-6 && replay.peak_slots<=slots,
        phase="Phase 2 closed-loop",grid=g.cells,steps,slots,peak_slots=replay.peak_slots,
        replay_error,fd_error,parameters=length(fd),gains_bar=replay.wall_gradient,central_differences=fd)
    report.passed || error("feedback Phase 2 failed: $(report)")
    report
end
