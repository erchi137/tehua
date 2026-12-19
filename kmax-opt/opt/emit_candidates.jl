# 输出候选设计及其代理量（漂移比、损失锥份额），供 verify/calibrate.mjs 做实测
using FusionConceptStage01
using LinearAlgebra, Printf
const ROOT = normpath(joinpath(@__DIR__, ".."))
include(joinpath(ROOT, "tools", "fusionconcept", "src", "l5", "L5Alpha.jl"))
using .L5Alpha
const LA = L5Alpha
include(joinpath(@__DIR__, "kmax_case.jl"))

const Z0 = [-0.52, -0.42, -0.25, -0.08, 0.08, 0.25, 0.42, 0.52]
const R0 = [0.18, 0.22, 0.22, 0.22, 0.22, 0.22, 0.22, 0.18]
const I0 = [7000.0, 1000, 1000, 1000, 1000, 1000, 1000, 7000]

baseline() = [(Z0[i], R0[i], I0[i]) for i in 1:8]
mirror_heavy() = [(Z0[i], R0[i], (i == 1 || i == 8) ? 8500.0 : 500.0) for i in 1:8]
central_heavy() = [(Z0[i], R0[i], (i == 1 || i == 8) ? 6000.0 : 1300.0) for i in 1:8]
uniform(k) = [(Z0[i], R0[i], I0[i] * k) for i in 1:8]
central_R(r) = [(Z0[i], (i == 1 || i == 8) ? 0.18 : r, I0[i]) for i in 1:8]
mirror_R(r) = [(Z0[i], (i == 1 || i == 8) ? r : 0.22, I0[i]) for i in 1:8]

const CANDIDATES = [
    ("baseline", baseline()),
    ("mirror_8500_500", mirror_heavy()),
    ("central_6000_1300", central_heavy()),
    ("uniform_1.15", uniform(1.15)),
    ("uniform_1.30", uniform(1.30)),
    ("centralR_0.25", central_R(0.25)),
    ("mirrorR_0.17", mirror_R(0.17)),
    ("centralR_0.20", central_R(0.20)),
]

case = kmax_case(free=:currents)
open(joinpath(ROOT, "data", "candidates.csv"), "w") do io
    println(io, "name,drift_ratio,f_lc,spec")
    for (name, spec) in CANDIDATES
        x = kmax_design_from_spec(case.layout, spec)
        obj = kmax_objective(case, x)
        spec_str = join([@sprintf("%.4f:%.4f:%.1f", z, r, i) for (z, r, i) in spec], "|")
        println(io, join((name, round(obj.drift_ratio; digits=6), round(obj.f_lc; digits=6), spec_str), ","))
    end
end
println("已写出 data/candidates.csv")
foreach(println, readlines(joinpath(ROOT, "data", "candidates.csv")))
