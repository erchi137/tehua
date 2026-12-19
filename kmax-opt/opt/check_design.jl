# ============================================================================
# check_design.jl — 用新版（2026-12-19，zip 5）FusionConcept 的 L5 几何约束与场核，
#                   复核第三轮采用方案（opt3）的几何可行性与场指标。
# ============================================================================
using FusionConceptStage01
using LinearAlgebra, Printf
const ROOT = normpath(joinpath(@__DIR__, ".."))
include(joinpath(ROOT, "tools", "fusionconcept", "src", "l5", "L5Alpha.jl"))
using .L5Alpha
const LA = L5Alpha
include(joinpath(@__DIR__, "kmax_case.jl"))

const ZC = [-0.42, -0.25, -0.08, 0.08, 0.25, 0.42]
const DESIGN_BASE = [( -0.52, 0.18, 7000.0), (-0.42, 0.22, 1000.0), (-0.25, 0.22, 1000.0), (-0.08, 0.22, 1000.0),
    (0.08, 0.22, 1000.0), (0.25, 0.22, 1000.0), (0.42, 0.22, 1000.0), (0.52, 0.18, 7000.0)]
const DESIGN_OPT2 = [(-0.56, 0.167, 9700.0), (-0.42, 0.30, 1100.0), (-0.25, 0.30, 1100.0), (-0.08, 0.30, 1100.0),
    (0.08, 0.30, 1100.0), (0.25, 0.30, 1100.0), (0.42, 0.30, 1100.0), (0.56, 0.167, 9700.0)]
const DESIGN_OPT3 = [(-0.56, 0.167, 9633.6568), (-0.42, 0.30, 1092.4765), (-0.25, 0.30, 1092.4765), (-0.08, 0.30, 1181.3902),
    (0.08, 0.30, 1181.3902), (0.25, 0.30, 1092.4765), (0.42, 0.30, 1092.4765), (0.56, 0.167, 9633.6568)]

case = kmax_case(free=:currents, amp_budget=26000.0, mirror_weight=10.0)
constraints = kmax_constraints(case)

for (name, spec) in (("baseline", DESIGN_BASE), ("opt2", DESIGN_OPT2), ("opt3", DESIGN_OPT3))
    x = kmax_design_from_spec(case.layout, spec)
    c = constraints(x)
    fm = kmax_field_metrics(case, x)
    obj = kmax_objective(case, x)
    @printf("\n[%s] amps=%.0f A  Bc=%.3f mT  Bt=%.3f mT  Rm=%.2f  drift=%.3f  f_lc=%.3f  objective=%.4f\n",
        name, sum(s[3] for s in spec), fm.center_T * 1e3, fm.throat_T * 1e3, fm.mirror_ratio,
        obj.drift_ratio, obj.f_lc, obj.value)
    for (n, m) in zip(c.names, c.margins)
        @printf("    %-22s margin=%+.4f\n", n, m)
    end
end
