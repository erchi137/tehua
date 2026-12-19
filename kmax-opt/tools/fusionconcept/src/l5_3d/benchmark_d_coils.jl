const D_COIL_CONTRACT = "free_fourier_coils_periodic_ct_dynamic_modes_v2"
const D_WALL_LIMIT_T = 1.20

function d_radial_clearance(wires,sagittas,required_radius)
    margin = Inf
    for (wire,sagitta) in zip(wires,sagittas)
        x = wire.vertices
        for j in axes(x,2)
            k = next_periodic(j,size(x,2))
            a,b = x[1,j],x[2,j]
            dx,dy = x[1,k]-a,x[2,k]-b
            t = clamp(-(a*dx+b*dy)/max(dx^2+dy^2,eps(Float64)),0.0,1.0)
            margin = min(margin,hypot(a+t*dx,b+t*dy)-wire.wire_radius-sagitta-required_radius)
        end
    end
    margin
end

function d_periodic_winding_gap(wires,sagittas,period)
    first_z = minimum(minimum(@view w.vertices[3,:])-w.wire_radius-s for (w,s) in zip(wires,sagittas))
    last_z = maximum(maximum(@view w.vertices[3,:])+w.wire_radius+s for (w,s) in zip(wires,sagittas))
    images = max(0,ceil(Int,(last_z-first_z)/period))
    margin = (images+1)*period-(last_z-first_z)
    for image in 1:images, (i,first) in pairs(wires), (j,second) in pairs(wires)
        allowance = first.wire_radius+second.wire_radius+sagittas[i]+sagittas[j]
        offset = (0.0,0.0,image*period)
        for a in axes(first.vertices,2), b in axes(second.vertices,2)
            c = next_periodic(a,size(first.vertices,2))
            d = next_periodic(b,size(second.vertices,2))
            aa,cc = L5Alpha.geom_col(first.vertices,a),L5Alpha.geom_col(first.vertices,c)
            bb = biot_add(L5Alpha.geom_col(second.vertices,b),offset)
            dd = biot_add(L5Alpha.geom_col(second.vertices,d),offset)
            distance2,_,_,_ = L5Alpha.geom_segment_pair(aa,cc,bb,dd)
            margin = min(margin,sqrt(distance2)-allowance)
        end
    end
    margin
end

function d_coil_clearances(case,wires,sagittas)
    stack = case.radius+case.radial_build
    radial = d_radial_clearance(wires,sagittas,stack)
    separation = d_periodic_winding_gap(wires,sagittas,2case.half_length)
    (;radial,periodic_separation=separation,passed=radial >= 0 && separation >= case.limits.min_gap)
end

function benchmark_d_start(case,seed)
    rng = MersenneTwister(seed)
    layout = L5Alpha.FourierLayout(3,16,4)
    certificate = L5Alpha.GeometryCertificate(layout)
    partials = [L5Alpha.FourierLayout(layout.order,layout.segments,j) for j in 1:layout.coil_count]
    for _ in 1:48
        parameters = Float64[]
        previous_sagittas = Float64[]
        for partial in partials
            admitted = false
            for _ in 1:1000
                # Sample the plane, position, size and current independently.
                # Reject only on winding feasibility and radial clearance.
                normal = normalize(randn(rng,3))
                tangent = normalize(cross(normal,randn(rng,3)))
                bitangent = cross(normal,tangent)
                radius = 1.85+0.60rand(rng)
                minor = radius-0.20rand(rng)*(radius-1.85)
                azimuth = 2π*rand(rng)
                offset = 0.45sqrt(rand(rng))
                center = [offset*cos(azimuth),offset*sin(azimuth),(rand(rng)-0.5)*2case.half_length]
                coefficients = zeros(3,layout.coefficient_count)
                coefficients[:,1] .= center
                coefficients[:,2] .= radius.*tangent
                coefficients[:,3] .= minor.*bitangent
                current = (rand(rng,Bool) ? 1 : -1)*(1e3+9e3rand(rng))
                wire_radius = 0.075
                trial = vcat(parameters,vec(coefficients),current,wire_radius)
                wires = L5Alpha.windings(partial,trial)
                sagitta = (π/layout.segments)^2*(radius+minor)/2
                d_radial_clearance((last(wires),),(sagitta,),case.radius+case.radial_build) >= 0 || continue
                sagittas = vcat(previous_sagittas,sagitta)
                d_periodic_winding_gap(wires,sagittas,2case.half_length) >= case.limits.min_gap || continue
                geometry = L5Alpha.manufacture(partial,trial,case.limits;gradients=false,certificate)
                geometry.feasible || continue
                d_coil_clearances(case,wires,geometry.metrics.sagittas).passed || continue
                parameters = trial
                previous_sagittas = geometry.metrics.sagittas
                admitted = true
                break
            end
            admitted || break
        end
        length(parameters) == layout.coil_count*L5Alpha.geom_block(layout) &&
            return (;layout,certificate,parameters,seed)
    end
    throw(ArgumentError("no admissible random planar D winding assembly for seed $seed"))
end

function d_wall_margins(run,wall_heat_limit)
    (;wall_field=1-run.peak_wall_field_T/D_WALL_LIMIT_T,
        heat_load=1-run.ledger.gross_radial_wall_heat_J/wall_heat_limit)
end

function d_coil_loss(run,reference,case,weight,energy_weight,geometry)
    mode = run.trace[end].mode.total
    heat = run.final_metrics.core_heat_J
    log1p(mode/reference.mode)-weight*heat/reference.heat+
        energy_weight*geometry.metrics.energy/case.limits.max_energy
end

function d_coil_gradient(run,reference,weight,layout;kwargs...)
    t = run.model
    unused_background_bar = FaceFluxes(t.grid)
    function objective!(bar,s,l,grid)
        mode = nonaxisymmetric_energy(s,grid).total
        heat = confinement_metrics(s,run.background,grid,run.core).core_heat_J
        mode_energy_vjp!(bar,s,grid,inv(reference.mode+mode))
        core_measurement_vjp!(bar,unused_background_bar,s,run.background,grid,run.core,-weight/reference.heat,0.0)
        log1p(mode/reference.mode)-weight*heat/reference.heat,TwoFluidLedger()
    end
    result = trajectory_adjoint(run.initial,t,run.background,run.steps,objective!;kwargs...)
    background_vjp(layout,run.field,t.grid,result.background_gradient)
end

function optimize_d_coils(case,start,baseline,wall_heat_limit;weight,energy_weight,iterations,current_scale)
    layout,x = start.layout,start.parameters
    initial = d_trajectory(case;wires=L5Alpha.windings(layout,x))
    reference = (;mode=baseline.trace[end].mode.total,heat=baseline.initial_metrics.core_heat_J)
    scale = fill(0.13case.radius,length(x))
    for coil in 1:layout.coil_count
        ids = L5Alpha.geom_indices(layout,coil)
        scale[ids[1:3]] .= 0.8case.radius
        scale[ids[4:9]] .= 1.6case.radius
        scale[ids[end-1]] = current_scale
        scale[ids[end]] = 0.0
    end
    function evaluate(y,need_gradient,measurement=nothing)
        parameters = x+scale.*y
        geometry = L5Alpha.manufacture(layout,parameters,case.limits;gradients=need_gradient,certificate=start.certificate)
        geometry.feasible || return nothing
        measured = if measurement !== nothing
            measurement
        elseif all(iszero,y)
            initial
        else
            wires = L5Alpha.windings(layout,parameters)
            d_coil_clearances(case,wires,geometry.metrics.sagittas).passed || return nothing
            evidence = holdout_trajectory(() -> d_trajectory(case;wires))
            evidence.completed || return nothing
            evidence.trajectory
        end
        all(>=(0),values(d_wall_margins(measured,wall_heat_limit))) || return nothing
        value = d_coil_loss(measured,reference,case,weight,energy_weight,geometry)
        need_gradient || return (;value,measurement=measured)
        energy = findfirst(==("energy"),geometry.names)
        gradient = scale.*(d_coil_gradient(measured,reference,weight,layout)-energy_weight*geometry.jacobian[energy,:])
        (;value,measurement=measured,gradient)
    end
    project = y -> clamp.(y,-1.0,1.0)
    adjust_direction = (y,d) -> tangent_coil_direction(case,start,scale,y,d,project)
    result = shared_projected_search(zeros(length(x)),project,evaluate,iterations;adjust_direction)
    (;start,parameters=x+scale.*result.coefficients,initial,run=result.measurement,trace=result.trace,
        weight,energy_weight,iterations,current_scale)
end

function d_seed_stability(run)
    growth = run.trace[end].mode.total/run.trace[1].mode.total
    (;growth,core_retention=run.core_retention,passed=growth >= 5)
end

function d_qualify_coils(case,trial,baselines,wall_heat_limit)
    coarse = d_comparison(baselines[1],trial.run)
    margins = d_wall_margins(trial.run,wall_heat_limit)
    wires = trial.run.wires
    layout = trial.start.layout
    manufactured = L5Alpha.manufacture(layout,trial.parameters,case.limits;gradients=false,
        certificate=trial.start.certificate)
    clearance = d_coil_clearances(case,wires,manufactured.metrics.sagittas)
    geometry = (;manufactured.names,manufactured.margins,manufactured.metrics,manufactured.feasible,clearance)
    engineering = engineering_3d(case,wires)
    representative_seed = L5Alpha.windings(layout,trial.start.parameters)
    variants = ((2,1.0,1.0),(1,0.5,1.0),(1,1.0,0.0))
    rows = Vector{NamedTuple}(undef,length(variants))
    seed_future = Threads.@spawn holdout_trajectory(() -> d_trajectory(case;refinement=2,wires=representative_seed))
    Threads.@threads for i in eachindex(variants)
        refinement,η_scale,hall = variants[i]
        evidence = holdout_trajectory(() -> d_trajectory(case;refinement,η_scale,hall,wires))
        if evidence.completed
            controlled = evidence.trajectory
            comparison = d_comparison(baselines[i+1],controlled)
            wall_margins = d_wall_margins(controlled,wall_heat_limit)
            rows[i] = (;completed=true,controlled,comparison,margins=wall_margins,
                passed=comparison.passed && all(>=(0),values(wall_margins)))
        else
            rows[i] = (;evidence...,passed=false)
        end
    end
    fine_seed = fetch(seed_future)
    initial_seed = (;coarse=d_seed_stability(trial.initial),
        refined=fine_seed.completed ? d_seed_stability(fine_seed.trajectory) : (;fine_seed...,passed=false))
    margin = engineering.audit["worst_normalized_engineering_margin"]
    front = if rows[1].completed && margin isa Real
        fine = rows[1].comparison
        discrepancy = max(relative_difference(coarse.core_retention,fine.core_retention),
            relative_difference(coarse.suppression,fine.suppression))
        heat_gain = trial.run.final_metrics.core_heat_J-baselines[1].final_metrics.core_heat_J
        efficiency = heat_gain/max(geometry.metrics.energy,eps(Float64))
        [coarse.core_retention,coarse.suppression,efficiency,min(margin,values(margins)...),discrepancy]
    else
        nothing
    end
    passed = coarse.passed && all(>=(0),values(margins)) && all(x -> x.passed,rows) &&
        geometry.feasible && clearance.passed && engineering.passed && front !== nothing &&
        initial_seed.coarse.passed && initial_seed.refined.passed
    (;trial,coarse,margins,refined=rows[1],η_half=rows[2],hall_off=rows[3],front,passed,
        initial_seed,geometry,engineering,wall_heat_limit)
end

function d_summary(r)
    t = r.trial
    g,b = t.run.model.grid,t.run.background
    projection = (;max_divergence_Wb_m3=M.max_divergence(b,g),
        axial_seam_difference_Wb=maximum(abs,(@view b.z[:,1,:])-(@view b.z[:,end,:])))
    review(x) = x.completed ? (;x.comparison,x.margins,x.passed,grid=x.controlled.model.grid.cells,
        steps=x.controlled.steps,trace=x.controlled.trace,peak_wall_field_T=x.controlled.peak_wall_field_T,
        gross_wall_heat_J=x.controlled.ledger.gross_radial_wall_heat_J) : x
    (;seed=t.start.seed,controller=D_COIL_CONTRACT,t.weight,t.energy_weight,t.iterations,
        t.current_scale,
        initial_parameters=t.start.parameters,optimized_parameters=t.parameters,
        initial_currents_A=[w.current for w in t.initial.wires],final_currents_A=[w.current for w in t.run.wires],
        initial_nonplanarity_m=L5Alpha.nonplanarity(t.initial.wires),final_nonplanarity_m=L5Alpha.nonplanarity(t.run.wires),
        layout=(;t.start.layout.order,t.start.layout.segments,t.start.layout.coil_count),
        image_pairs=t.run.field.image_pairs,projection,training_cells=g.cells,
        peak_wall_field_T=t.run.peak_wall_field_T,gross_wall_heat_J=t.run.ledger.gross_radial_wall_heat_J,
        wall_heat_limit_J=r.wall_heat_limit,loss_trace=t.trace,r.initial_seed,r.geometry,r.engineering,
        r.coarse,r.margins,refined=review(r.refined),eta_half=review(r.η_half),hall_off=review(r.hall_off),
        r.front,r.passed)
end

function run_benchmark_d(case)
    case.cells == (10,8,12) || throw(ArgumentError("D2 coil training requires the fixed 10×8×12 grid"))
    variants = ((1,1.0,1.0),(2,1.0,1.0),(1,0.5,1.0),(1,1.0,0.0))
    baselines = Vector{NamedTuple}(undef,length(variants))
    Threads.@threads for i in eachindex(variants)
        refinement,η_scale,hall = variants[i]
        baselines[i] = d_trajectory(case;refinement,η_scale,hall)
    end
    coarse = first(baselines)
    d1 = (;coarse=d1_result(coarse),fine=d1_result(baselines[2]))
    if !(d1.coarse.passed && d1.fine.passed)
        return (;passed=false,d1,representative=nothing,rows=NamedTuple[],front=Int[])
    end
    wall_heat_limit = 0.12M.inventory(coarse.initial,coarse.model.grid).total[4]
    options = ((715,1.0,0.08,7,1.8e6),(39173,2.2,0.12,8,2.2e6))
    rows = Vector{NamedTuple}(undef,length(options))
    Threads.@threads for j in eachindex(options)
        seed,weight,energy_weight,iterations,current_scale = options[j]
        start = benchmark_d_start(case,seed)
        trial = optimize_d_coils(case,start,coarse,wall_heat_limit;weight,energy_weight,iterations,current_scale)
        rows[j] = d_qualify_coils(case,trial,baselines,wall_heat_limit)
    end
    qualified = findall(r -> r.passed,rows)
    front = qualified[M.pareto_indices([rows[j].front for j in qualified],[1,1,1,1,-1])]
    representative = isempty(front) ? nothing : rows[front[argmax([rows[j].refined.comparison.core_retention for j in front])]]
    (;passed=!isempty(front),d1,rows,front,representative)
end
