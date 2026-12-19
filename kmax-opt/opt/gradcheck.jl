using FusionConceptStage01
using LinearAlgebra, Printf
const ROOT = normpath(joinpath(@__DIR__, ".."))
include(joinpath(ROOT, "tools", "fusionconcept", "src", "l5", "L5Alpha.jl"))
using .L5Alpha
const LA = L5Alpha
include(joinpath(@__DIR__, "kmax_case.jl"))

function check(case, x, label; free_ids=findall(case.lower .< case.upper))
    base = kmax_objective(case, x)
    @printf("\n[%s] value=%.6f  line=%.5f orbit=%.5f band=%.5f mono=%.5f\n",
        label, base.value, base.line_value, base.orbit_value, base.band_cost, base.mono_cost)
    worst = 0.0
    for id in free_ids
        h = 1.0
        xp = copy(x); xp[id] += h
        xm = copy(x); xm[id] -= h
        fd = (kmax_objective(case, xp).value - kmax_objective(case, xm).value) / (2h)
        rel = abs(fd - base.gradient[id]) / max(abs(fd), 1e-12)
        worst = max(worst, rel)
        @printf("  id=%3d adj=%+12.5e fd=%+12.5e rel=%.2e\n", id, base.gradient[id], fd, rel)
    end
    @printf("  最大相对误差 %.2e\n", worst)
end

case = kmax_case(free=:currents)
check(case, copy(case.x0), "基线（无纹波）")

# 造一个非单调的电流分布，检验单调惩罚项的伴随梯度
x = copy(case.x0)
for (c, I) in enumerate((7000.0, 1800.0, 200.0, 2600.0, 300.0, 1900.0, 900.0, 7000.0))
    ids = LA.geom_indices(case.layout, c)
    x[ids[end-1]] = I
end
check(case, x, "纹波分布（单调项激活）")
