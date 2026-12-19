# ============================================================================
# kmax_case.jl — 把 kmax-sim 的 8 线圈磁镜装进 FusionConcept L5 的 Fourier 线圈表示
#
# 依赖：调用方已 `using FusionConceptStage01`、include 了 L5Alpha.jl 并定义 `LA`。
#
# 单位：SI。线圈几何用 L5 的 Fourier 布局（每线圈 order 阶谐波 + 电流 + 导体软核半径）。
# 案例在 L5 的 "open"（线性磁镜）分支下运行：区域为圆柱，目标是压低
#   ① 磁力线损失（端部 B 升高的镜比项） ② 引导中心轨道损失（壁面贴近）。
# ============================================================================

const KMAX_NCOILS = 8
const KMAX_WALL_R = 0.14      # 真空室半径 m（与 kmax-sim 一致）
const KMAX_LOSS_Z = 0.68      # 轴向损失面 |z| m
const KMAX_WIRE_R = 0.012     # 线圈导体软核半径 m
const KMAX_E = 1.602176634e-19
const KMAX_QM = 1.6e5         # kmax-sim 的 q/m (C/kg)

# 初始 KMAX 位形 (z, R, I)，按 z 升序；第 1/8 个是镜像线圈
const KMAX_SEED_COILS = (
    (-0.52, 0.18, 7000.0),
    (-0.42, 0.22, 1000.0),
    (-0.25, 0.22, 1000.0),
    (-0.08, 0.22, 1000.0),
    ( 0.08, 0.22, 1000.0),
    ( 0.25, 0.22, 1000.0),
    ( 0.42, 0.22, 1000.0),
    ( 0.52, 0.18, 7000.0),
)

"""kmax-sim 的动力学等价伪粒子：m = e 使 ½v² = K_eV；q = m·(q/m) 保持回旋频率。"""
kmax_species(energy_eV) = LA.ParticleSpecies(KMAX_E, KMAX_E * KMAX_QM, energy_eV)

function kmax_seed_parameters(layout, spec=KMAX_SEED_COILS)
    coefficients = zeros(3, layout.coefficient_count, layout.coil_count)
    currents = zeros(layout.coil_count)
    for (c, (z, R, I)) in enumerate(spec)
        coefficients[:, 1, c] .= (0.0, 0.0, z)   # 圆心
        coefficients[:, 2, c] .= (R, 0.0, 0.0)   # R·cos(t)
        coefficients[:, 3, c] .= (0.0, R, 0.0)   # R·sin(t)
        currents[c] = I
    end
    radii = fill(KMAX_WIRE_R, layout.coil_count)
    (; coefficients, currents, radii)
end

"由 (z, R, I) 规格直接得到设计向量（用于评估已知候选）。"
function kmax_design_from_spec(layout, spec)
    seed = kmax_seed_parameters(layout, spec)
    LA.pack(layout, seed.coefficients, seed.currents, seed.radii)
end

"""
构造 KMAX 案例。

`free`：
  :currents —— 只放开 8 路电流（刚性线圈，工程可实现的改造）
  :geometry —— 电流 + 线圈轴向位置(±0.10 m) + 线圈半径(±0.05 m)
"""
function kmax_case(; segments::Int=16, order::Int=3, free::Symbol=:currents,
        field_floor::Float64=2.0e-3, orbit_weight::Float64=0.0,
        field_weight::Float64=0.0, mono_weight::Float64=400.0,
        drift_weight::Float64=1.0, mirror_weight::Float64=1.0,
        amp_budget::Float64=20000.0,
        clearance::Float64=0.015, min_gap::Float64=0.03, min_bend_radius::Float64=0.12,
        max_total_length::Float64=15.0, max_energy::Float64=45.0,
        max_force::Float64=1.0e6, max_peak_field_T::Float64=0.15)

    layout = LA.FourierLayout(order, segments, KMAX_NCOILS)
    seed = kmax_seed_parameters(layout)
    x0 = LA.pack(layout, seed.coefficients, seed.currents, seed.radii)

    lower = copy(x0)
    upper = copy(x0)
    scale = ones(length(x0))
    for c in 1:layout.coil_count
        ids = LA.geom_indices(layout, c)
        is_mirror = c == 1 || c == layout.coil_count
        current_id = ids[end-1]
        lower[current_id] = is_mirror ? 2000.0 : 100.0
        upper[current_id] = is_mirror ? 12000.0 : 4000.0
        scale[current_id] = 1000.0
        if free === :geometry
            z_id = ids[3]                       # a₀ 的 z 分量 = 线圈轴向位置
            lower[z_id] = x0[z_id] - 0.10
            upper[z_id] = x0[z_id] + 0.10
            scale[z_id] = 0.05
            for id in (ids[4], ids[8])          # cos(t) 的 x 与 sin(t) 的 y = 线圈半径
                lower[id] = x0[id] - 0.05
                upper[id] = x0[id] + 0.05
                scale[id] = 0.02
            end
        end
    end

    region = LA.CylinderRegion(KMAX_WALL_R, KMAX_LOSS_Z)
    launch_region = LA.CylinderRegion(0.06, 0.10)
    line_region = LA.CylinderRegion(0.07, 0.12)
    limits = LA.GeometryLimits(region; clearance=clearance, min_gap=min_gap,
        min_bend_radius=min_bend_radius, max_total_length=max_total_length,
        max_energy=max_energy, max_force=max_force, max_peak_field_T=max_peak_field_T)

    # 场线出发点：中心等离子体柱内，含接近边缘的大半径点（漂移损失在这里出现）
    launches = [(0.000, 0.000, 0.00), (0.040, 0.000, 0.10), (-0.030, 0.025, -0.12),
        (0.055, 0.000, 0.20), (0.000, 0.050, -0.20), (0.020, -0.040, 0.05),
        (0.085, 0.000, 0.00), (0.000, 0.090, -0.15), (0.100, 0.000, 0.18)]

    # 轨道样本：(场线点号, 物种号, |v∥/v|)。0.9 接近损失锥，0.15 是深陷粒子
    orbits = Tuple{Int,Int,Float64}[]
    for (li, pitch) in ((1, 0.30), (1, 0.90), (2, 0.45), (3, 0.70),
            (4, 0.30), (5, 0.55), (6, 0.85), (2, 0.15),
            (7, 0.40), (7, 0.80), (8, 0.60), (9, 0.35))
        push!(orbits, (li, 1, pitch))
        push!(orbits, (li, 2, pitch))
    end

    (; kind=:open, workload=:axial_well, seed=113, budget=1.0, handedness=1,
        layout, x0, lower, upper, scale, region, launch_region, line_region,
        limits, certificate=nothing, physical_reserve_m=0.0,
        minor=KMAX_WALL_R, axial=KMAX_LOSS_Z,
        field_floor, orbit_weight, field_weight, mono_weight, drift_weight, mirror_weight,
        amp_budget,
        field_target_T=kmax_center_field(layout, x0),
        drift_ref=kmax_drift_metric(layout, x0),
        z_grid=collect(range(0.0, 0.49; length=26)),
        launches, orbits,
        species=(kmax_species(1500.0), kmax_species(100.0)),
        free)
end

"设计点中心场（由基线位形在运行时测出，作为优化的场强基准）。"
function kmax_center_field(layout, design)
    field = LA.prepare_field(LA.windings(layout, design))
    sqrt(sum(abs2, LA.magnetic_field(field, (0.0, 0.0, 0.0))))
end

"""
漂移代理 D = mean((ΔB/Δz / B²)²)，在 z ∈ [0, 0.49] 上取样。

梯度/曲率漂移速度 v_d ∝ ρ|∇B|/B = (m v/q)·|∇B|/B²，所以 |∇B|/B² 越大，
同一批粒子在多次反弹后会更快漂到壁上。KMAX 的实测径向损失正是这个机制主导。
"""
function kmax_drift_metric(layout, design; z_grid=collect(range(0.0, 0.49; length=26)))
    field = LA.prepare_field(LA.windings(layout, design))
    total = 0.0
    for sign in (1.0, -1.0)
        Bn = [sqrt(sum(abs2, LA.magnetic_field(field, (0.0, 0.0, sign * z)))) for z in z_grid]
        for k in 1:(length(Bn) - 1)
            dz = z_grid[k + 1] - z_grid[k]
            total += ((Bn[k + 1] - Bn[k]) / (Bn[k]^2 * dz))^2
        end
    end
    total / (2 * (length(z_grid) - 1))
end

"""KMAX 目标函数：磁力线损失 + 轨道损失（都来自 L5 的伴随梯度核）+ 中心场下限。"""
function kmax_objective(case, design)
    field = LA.prepare_field(LA.windings(case.layout, design))
    launches = case.launches
    n = length(launches)
    floor_weight = 2.0

    # 中心场锁定在基线设计点：否则优化器只会压低中心场、抬高镜比，
    # 得到"场强不同"的不可比方案。这一项让比较发生在同一个中心场下。
    origin = (0.0, 0.0, 0.0)
    B0 = LA.magnetic_field(field, origin)
    Bc = sqrt(sum(abs2, B0))
    ratio = (Bc - case.field_target_T) / case.field_target_T
    band_cost = case.field_weight * ratio^2
    band_grad = LA.field_gradient_buffer(field)
    LA.field_vjp!(band_grad, field, origin,
        LA.scale3(B0, 2.0 * case.field_weight * ratio / (case.field_target_T * Bc)))
    band_pullback = LA.winding_pullback(case.layout, band_grad.vertices, band_grad.currents, band_grad.radii)

    # 轴向场单调性：磁镜的 |B| 应从中心单调升到喉部。否则线圈电流的非单调分布
    # 会在轴上造出局部极小（磁井），真实全轨道里表现为明显的径向漂移损失。
    # 两侧都要检查：只约束 +z 侧会让优化器把左端的镜比"卖"给右端。
    mono_cost = 0.0
    mono_grad = LA.field_gradient_buffer(field)
    Bsp = [LA.magnetic_field(field, (0.0, 0.0, z)) for z in case.z_grid]
    Bsn = [LA.magnetic_field(field, (0.0, 0.0, -z)) for z in case.z_grid]
    Bp = [sqrt(sum(abs2, b)) for b in Bsp]
    Bm = [sqrt(sum(abs2, b)) for b in Bsn]
    zneg = -case.z_grid
    for (points, Bs_, Bn_) in ((((0.0, 0.0, z) for z in case.z_grid), Bsp, Bp),
            (((0.0, 0.0, z) for z in zneg), Bsn, Bm))
        pts = collect(points)
        for k in 1:(length(Bn_) - 1)
            excess = (Bn_[k] - Bn_[k + 1]) / case.field_target_T
            excess <= 0 && continue
            mono_cost += case.mono_weight * excess^2
            weight = 2.0 * case.mono_weight * excess / case.field_target_T
            LA.field_vjp!(mono_grad, field, pts[k], LA.scale3(Bs_[k], weight / Bn_[k]))
            LA.field_vjp!(mono_grad, field, pts[k + 1], LA.scale3(Bs_[k + 1], -weight / Bn_[k + 1]))
        end
    end
    mono_pullback = LA.winding_pullback(case.layout, mono_grad.vertices, mono_grad.currents, mono_grad.radii)

    # 漂移代理项：grad-B / 曲率漂移 ∝ |∇B|/B²，两侧取平均
    drift_cost = 0.0
    drift_grad = LA.field_gradient_buffer(field)
    nseg = length(case.z_grid) - 1
    drift_ratio = 0.0
    for (pts, Bs_, Bn_) in ((((0.0, 0.0, z) for z in case.z_grid), Bsp, Bp),
            (((0.0, 0.0, z) for z in zneg), Bsn, Bm))
        pts = collect(pts)
        side_cost = 0.0
        for k in 1:nseg
            dz = abs(pts[k + 1][3] - pts[k][3])
            b1, b2 = Bn_[k], Bn_[k + 1]
            side_cost += ((b2 - b1) / (b1^2 * dz))^2
        end
        drift_cost += side_cost / nseg
        if case.drift_weight > 0
            for k in 1:nseg
                dz = abs(pts[k + 1][3] - pts[k][3])
                b1, b2 = Bn_[k], Bn_[k + 1]
                chi = (b2 - b1) / (b1^2 * dz)
                scale = chi * case.drift_weight / (2.0 * nseg * case.drift_ref)
                db1 = 2.0 * scale * (b1 - 2.0 * b2) / (b1^3 * dz)
                db2 = 2.0 * scale / (b1^2 * dz)
                LA.field_vjp!(drift_grad, field, pts[k], LA.scale3(Bs_[k], db1 / b1))
                LA.field_vjp!(drift_grad, field, pts[k + 1], LA.scale3(Bs_[k + 1], db2 / b2))
            end
        end
    end
    drift_pullback = LA.winding_pullback(case.layout, drift_grad.vertices, drift_grad.currents, drift_grad.radii)
    drift_ratio = (drift_cost / 2.0) / case.drift_ref
    drift_value = case.drift_weight * drift_ratio

    # 用 p-范数把"两端较弱的镜比"变光滑：f_eff = (f₊ᴾ + f₋ᴾ)^(1/P) ≥ max(f₊, f₋)。
    # 对称位形下两端相等，硬 max 会在起点制造不可导点，让线搜索失效。
    p_lc = 4.0
    f_plus = 1.0 - sqrt(1.0 - clamp(Bc / Bp[end], 0.0, 0.99))
    f_minus = 1.0 - sqrt(1.0 - clamp(Bc / Bm[end], 0.0, 0.99))
    f_lc = (f_plus^p_lc + f_minus^p_lc)^(1.0 / p_lc)
    mirror_cost = case.mirror_weight * f_lc
    mirror_grad = LA.field_gradient_buffer(field)
    for (f_side, Bt, Bs_end, point) in (
            (f_plus, Bp[end], Bsp[end], (0.0, 0.0, case.z_grid[end])),
            (f_minus, Bm[end], Bsn[end], (0.0, 0.0, -case.z_grid[end])))
        d_eff = p_lc * f_side^(p_lc - 1) / (p_lc * f_lc^(p_lc - 1))
        ratio_lc = clamp(Bc / Bt, 0.0, 0.99)
        dphi = 0.5 / sqrt(1.0 - ratio_lc)
        LA.field_vjp!(mirror_grad, field, (0.0, 0.0, 0.0),
            LA.scale3(B0, d_eff * case.mirror_weight * dphi / (Bt * Bc)))
        LA.field_vjp!(mirror_grad, field, point,
            LA.scale3(Bs_end, -d_eff * case.mirror_weight * dphi * Bc / (Bt^3)))
    end
    mirror_pullback = LA.winding_pullback(case.layout, mirror_grad.vertices, mirror_grad.currents, mirror_grad.radii)

    partial = Vector{Tuple{Float64,Vector{Float64}}}(undef, n)
    Threads.@threads for j in 1:n
        point = launches[j]
        grad = LA.field_gradient_buffer(field)
        cost = 0.0
        B = LA.magnetic_field(field, point)
        strength = sqrt(sum(abs2, B))
        failed = false
        if strength < case.field_floor
            shortfall = (case.field_floor - strength) / case.field_floor
            LA.field_vjp!(grad, field, point,
                LA.scale3(B, -2.0 * floor_weight * shortfall / (strength * case.field_floor)))
            cost += floor_weight * shortfall^2
        end
        if case.orbit_weight > 0
            for direction in (-1.0, 1.0)
                try
                    cost += LA.open_line_loss!(grad, field, case, point, direction)
                catch err
                    err isa DomainError || rethrow()
                    failed = true
                end
            end
        end
        partial[j] = (failed ? Inf : cost,
            LA.winding_pullback(case.layout, grad.vertices, grad.currents, grad.radii))
    end

    line_value = sum(first, partial) / n
    orbit_value = 0.0
    orbit_gradient = zeros(length(design))
    m = length(case.orbits)
    if case.orbit_weight > 0 && m > 0
        orbital = Vector{Tuple{Float64,Vector{Float64}}}(undef, m)
        Threads.@threads for j in 1:m
            li, si, pitch = case.orbits[j]
            grad = LA.field_gradient_buffer(field)
            loss = try
                LA.orbit_loss!(grad, field, case, case.species[si], launches[li], pitch)
            catch err
                err isa DomainError || rethrow()
                Inf
            end
            orbital[j] = (loss,
                LA.winding_pullback(case.layout, grad.vertices, grad.currents, grad.radii))
        end
        orbit_value = sum(first, orbital) / m
        orbit_gradient = case.orbit_weight .* sum(last, orbital) / m
    end

    value = line_value + orbit_value + band_cost + mono_cost + drift_value + mirror_cost
    any(!isfinite, (value, line_value, orbit_value)) &&
        return (; value=Inf, gradient=fill(NaN, length(design)), line_value, orbit_value,
            band_cost, mono_cost, drift_value, drift_ratio=NaN, mirror_cost, f_lc=NaN)

    gradient = sum(last, partial) / n .+ orbit_gradient .+
               band_pullback .+ mono_pullback .+ drift_pullback .+ mirror_pullback
    (; value, gradient, line_value, orbit_value, band_cost, mono_cost, drift_value, drift_ratio,
        mirror_cost, f_lc=mirror_cost / max(case.mirror_weight, eps()))
end

"""装置的场指标：中心场、喉部场（镜像线圈处）、镜比，以及轴向损失面处的场。"""
function kmax_field_metrics(case, design)
    field = LA.prepare_field(LA.windings(case.layout, design))
    cois = LA.windings(case.layout, design)
    zs = [c.vertices[3, :] for c in cois]
    z_axis = (minimum(minimum.(zs)) + maximum(maximum.(zs))) / 2
    Bc = sqrt(sum(abs2, LA.magnetic_field(field, (0.0, 0.0, 0.0))))
    Bz = [sqrt(sum(abs2, LA.magnetic_field(field, (0.0, 0.0, z)))) for z in range(-0.68, 0.68; length=137)]
    throat = maximum(Bz)
    (; center_T=Bc, throat_T=throat, mirror_ratio=throat / Bc,
        end_T=Bz[end], peak_z=collect(range(-0.68, 0.68; length=137))[argmax(Bz)],
        currents=[cois[c].current for c in 1:length(cois)],
        radii=[maximum(sqrt.(cois[c].vertices[1, :] .^ 2 .+ cois[c].vertices[2, :] .^ 2)) for c in 1:length(cois)],
        centers=[sum(cois[c].vertices[3, :]) / size(cois[c].vertices, 2) for c in 1:length(cois)])
end

"""
约束集合：几何制造裕度（来自 L5 的 manufacture）+ 总安匝预算（线性行）。

安匝预算是真实装置的电源/热负荷上限；没有它，优化器只会不停加电流。
"""
function kmax_constraints(case)
    function constraints(x, gradients=true)
        m = LA.manufacture(case.layout, x, case.limits; gradients=gradients)
        total = 0.0
        row = gradients ? zeros(length(x)) : nothing
        for c in 1:case.layout.coil_count
            id = LA.geom_indices(case.layout, c)[end-1]
            total += abs(x[id])
            if gradients
                row[id] = -sign(x[id]) / case.amp_budget
            end
        end
        margin = (case.amp_budget - total) / case.amp_budget
        (; names=vcat(m.names, "amp_turns"), margins=vcat(m.margins, margin),
            jacobian=gradients ? vcat(m.jacobian, permutedims(row)) : nothing,
            metrics=m.metrics)
    end
    constraints
end
