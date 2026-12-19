# ============================================================================
# run_optimize.jl — 用 FusionConcept L5 的伴随优化器改造 KMAX 线圈位形
#
# 用法（在 kmax-opt 目录下）：
#   julia --project=opt -t 4 opt/run_optimize.jl --free=currents --iters=60
#   julia --project=opt -t 4 opt/run_optimize.jl --free=geometry --iters=60 --warm=true
# ============================================================================

using FusionConceptStage01
using LinearAlgebra, Printf, TOML

const ROOT = normpath(joinpath(@__DIR__, ".."))
include(joinpath(ROOT, "tools", "fusionconcept", "src", "l5", "L5Alpha.jl"))
using .L5Alpha
const LA = L5Alpha
include(joinpath(@__DIR__, "kmax_case.jl"))

function parse_args(args)
    options = Dict{String,String}("free" => "currents", "iters" => "30", "warm" => "false",
        "amps" => "20000", "out" => joinpath(ROOT, "data"))
    for arg in args
        startswith(arg, "--") || continue
        body = arg[3:end]
        key, value = if occursin('=', body)
            parts = split(body, '='; limit=2)
            (parts[1], parts[2])
        else
            (body, "true")
        end
        options[key] = value
    end
    (; free=Symbol(options["free"]), iters=parse(Int, options["iters"]),
        out=abspath(options["out"]), warm=options["warm"] == "true",
        amps=parse(Float64, options["amps"]))
end

function describe(label, case, design, objective)
    metrics = kmax_field_metrics(case, design)
    @printf("%-9s objective=%8.5f  f_lc=%6.3f  drift=%6.3f  mono=%7.4f | B_c=%6.2f mT  B_t=%6.2f mT  Rm=%5.2f\n",
        label, objective.value, objective.f_lc, objective.drift_ratio, objective.mono_cost,
        metrics.center_T * 1e3, metrics.throat_T * 1e3, metrics.mirror_ratio)
    metrics
end

function main(args)
    opts = parse_args(args)
    case = kmax_case(free=opts.free, amp_budget=opts.amps, mirror_weight=10.0)
    if opts.warm
        warm_path = joinpath(opts.out, "optimized-currents.toml")
        isfile(warm_path) || error("--warm 需要先跑出 $(warm_path)")
        currents = TOML.parsefile(warm_path)["optimized"]["currents_A"]
        for (c, value) in enumerate(currents)
            id = LA.geom_indices(case.layout, c)[end-1]
            case.x0[id] = clamp(Float64(value), case.lower[id], case.upper[id])
        end
        println("热启动：采用 optimized-currents.toml 的电流作为几何优化起点")
    end
    @printf("KMAX 案例：%d 个线圈，%d 个设计变量（free=%s），安匝预算 %.0f A\n",
        KMAX_NCOILS, count(case.lower .< case.upper), String(opts.free), case.amp_budget)

    constraints = kmax_constraints(case)
    start = copy(case.x0)
    initial = constraints(start)
    println("初始约束裕度：", [@sprintf("%s=%.3f", n, m) for (n, m) in zip(initial.names, initial.margins)])
    initial.margins[end] >= 0 || error("初始设计超出安匝预算")
    @printf("初始几何：能量=%.1f J，总长=%.2f m，最大曲率=%.2f 1/m，最小间隙=%.3f m，壁间隙=%.3f m\n",
        initial.metrics.energy, initial.metrics.total_length, initial.metrics.max_curvature,
        initial.metrics.winding_separation, initial.metrics.wall_clearance)

    t0 = time()
    base = kmax_objective(case, start)
    @printf("起点目标：%.5f（梯度范数 %.3f，%.1f s）\n", base.value, norm(base.gradient), time() - t0)
    base_metrics = describe("start", case, start, base)

    mkpath(opts.out)
    options = LA.OptimizerOptions(iterations=opts.iters, outer_iterations=2,
        max_step_norm=0.5, gradient_tol=1e-7)
    t1 = time()
    result = LA.optimize(x -> kmax_objective(case, x), constraints, start;
        lower=case.lower, upper=case.upper, scale=case.scale, options)
    elapsed = time() - t1

    final_metrics = kmax_field_metrics(case, result.x)
    final_objective = kmax_objective(case, result.x)
    @printf("优化完成：%s，%d 次迭代，%.1f s，目标 %.5f → %.5f（Δ=%.5f）\n",
        String(result.status), length(result.history), elapsed,
        base.value, final_objective.value, final_objective.value - base.value)
    @printf("约束可行性=%s，最大违约=%.2e\n", result.feasible, max(0.0, -minimum(result.margins)))
    final_geom = constraints(result.x)
    println("最终约束裕度：", [@sprintf("%s=%.3f", n, m) for (n, m) in zip(final_geom.names, final_geom.margins)])
    @printf("最终：能量=%.1f J（上限 %.0f），总长=%.2f m，最小间隙=%.3f m\n",
        final_geom.metrics.energy, case.limits.max_energy, final_geom.metrics.total_length,
        final_geom.metrics.winding_separation)
    describe("optimized", case, result.x, final_objective)

    @printf("\n%-4s %12s %12s %12s %10s\n", "线圈", "z 基准[m]", "z 优化[m]", "R 优化[m]", "I 优化[A]")
    for c in 1:KMAX_NCOILS
        @printf("#%-3d %12.3f %12.3f %12.3f %10.0f   (基准 I=%.0f)\n", c,
            KMAX_SEED_COILS[c][1], final_metrics.centers[c], final_metrics.radii[c],
            final_metrics.currents[c], KMAX_SEED_COILS[c][3])
    end
    @printf("\nB_c: %.2f → %.2f mT   B_t: %.2f → %.2f mT   Rm: %.2f → %.2f\n",
        base_metrics.center_T * 1e3, final_metrics.center_T * 1e3,
        base_metrics.throat_T * 1e3, final_metrics.throat_T * 1e3,
        base_metrics.mirror_ratio, final_metrics.mirror_ratio)

    # ---- 记录数据 ----
    tag = String(opts.free)
    receipt = Dict{String,Any}(
        "case" => Dict("name" => "KMAX", "ncoils" => KMAX_NCOILS, "free" => tag,
            "wall_radius_m" => KMAX_WALL_R, "loss_z_m" => KMAX_LOSS_Z,
            "wire_radius_m" => KMAX_WIRE_R, "amp_budget_A" => case.amp_budget,
            "field_floor_T" => case.field_floor),
        "baseline" => Dict("objective" => base.value, "f_lc" => base.f_lc,
            "drift_ratio" => base.drift_ratio, "mono" => base.mono_cost,
            "center_T" => base_metrics.center_T, "throat_T" => base_metrics.throat_T,
            "mirror_ratio" => base_metrics.mirror_ratio,
            "currents_A" => [KMAX_SEED_COILS[c][3] for c in 1:KMAX_NCOILS],
            "z_m" => [KMAX_SEED_COILS[c][1] for c in 1:KMAX_NCOILS],
            "radii_m" => [KMAX_SEED_COILS[c][2] for c in 1:KMAX_NCOILS]),
        "optimized" => Dict("objective" => final_objective.value, "f_lc" => final_objective.f_lc,
            "drift_ratio" => final_objective.drift_ratio, "mono" => final_objective.mono_cost,
            "center_T" => final_metrics.center_T, "throat_T" => final_metrics.throat_T,
            "mirror_ratio" => final_metrics.mirror_ratio,
            "currents_A" => final_metrics.currents, "z_m" => final_metrics.centers,
            "radii_m" => final_metrics.radii),
        "solver" => Dict("status" => String(result.status), "iterations" => length(result.history),
            "elapsed_s" => elapsed, "julia" => string(VERSION), "threads" => Threads.nthreads()),
        "constraint_names" => result.names, "constraint_margins" => result.margins,
    )
    receipt_path = joinpath(opts.out, "optimized-$tag.toml")
    open(io -> TOML.print(io, receipt; sorted=true), receipt_path, "w")

    device_path = joinpath(opts.out, "device-$tag.json")
    open(device_path, "w") do io
        coils_json = join([string("{\"z\":", round(final_metrics.centers[c]; digits=5),
            ",\"R\":", round(final_metrics.radii[c]; digits=5),
            ",\"I\":", round(final_metrics.currents[c]; digits=3), "}") for c in 1:KMAX_NCOILS], ",")
        base_json = join([string("{\"z\":", KMAX_SEED_COILS[c][1], ",\"R\":", KMAX_SEED_COILS[c][2],
            ",\"I\":", KMAX_SEED_COILS[c][3], "}") for c in 1:KMAX_NCOILS], ",")
        println(io, "{\"tag\":\"", tag, "\",\"coils\":[", coils_json, "],\"baseline\":[", base_json, "]}")
    end

    history_path = joinpath(opts.out, "convergence-$tag.csv")
    open(history_path, "w") do io
        println(io, "outer,iteration,objective,augmented,max_violation,projected_gradient")
        for row in result.history
            println(io, join((row.outer, row.iteration, row.value, row.augmented_value,
                row.max_violation, row.projected_gradient_norm), ","))
        end
    end

    profile_path = joinpath(opts.out, "profile-$tag.csv")
    b0 = LA.prepare_field(LA.windings(case.layout, start))
    b1 = LA.prepare_field(LA.windings(case.layout, result.x))
    open(profile_path, "w") do io
        println(io, "z_m,b_baseline_T,b_optimized_T")
        for z in range(-0.68, 0.68; length=137)
            B0 = sqrt(sum(abs2, LA.magnetic_field(b0, (0.0, 0.0, z))))
            B1 = sqrt(sum(abs2, LA.magnetic_field(b1, (0.0, 0.0, z))))
            println(io, join((round(z; digits=4), B0, B1), ","))
        end
    end

    println("\n已写出：", receipt_path)
    println("        ", device_path)
    println("        ", history_path)
    println("        ", profile_path)
    return 0
end

exit(main(ARGS))
