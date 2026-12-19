# 用 data/calibration.csv 拟合代理目标 J = a·drift + b·f_lc 的权重
using DelimitedFiles, LinearAlgebra, Printf
const ROOT = normpath(joinpath(@__DIR__, ".."))
const rows = readdlm(joinpath(ROOT, "data", "calibration.csv"), ',', String)
const header = rows[1, :]
@assert header == ["name", "drift_ratio", "f_lc", "loss", "loss_rate"]

name = rows[2:end, 1]
drift = parse.(Float64, rows[2:end, 2])
flc = parse.(Float64, rows[2:end, 3])
loss = parse.(Float64, rows[2:end, 4])

# 最小二乘：loss ≈ c0 + a·drift + b·f_lc
A = hcat(ones(length(loss)), drift, flc)
coef = A \ loss
c0, a, b = coef
@printf("拟合：loss ≈ %.1f + %.1f·drift + %.1f·f_lc   （R² 见下）\n", c0, a, b)
pred = A * coef
ss_res = sum((loss .- pred) .^ 2)
ss_tot = sum((loss .- sum(loss) / length(loss)) .^ 2)
@printf("R² = %.3f\n", 1 - ss_res / ss_tot)

# 归一化到 a=1 的权重形式
@printf("建议权重： drift_weight = 1.0， mirror_weight = %.3f\n", b / a)

@printf("\n%-20s %6s %6s %8s %8s\n", "候选", "实测", "预测", "drift", "f_lc")
order = sortperm(loss)
for i in order
    @printf("%-20s %6.0f %6.0f %8.3f %8.3f\n", name[i], loss[i], pred[i], drift[i], flc[i])
end
