# kmax-opt —— 用 FusionConcept 优化 KMAX 磁镜线圈

把 `kmax-sim` 里的 KMAX 8 线圈磁镜装置，接进 FusionConcept 的 L5 线圈/轨道优化栈
（Fourier 线圈参数化 + 伴随梯度 + 制造几何约束），用它的优化器搜索线圈电流与几何，
再用 KMAX 原生的全轨道 Boris 仿真（与网页版同一份 `field.js` / `particles.js`）做验收。

**一句话结论**：两轮搜索后采用 **中心线圈 R=0.30 m、镜像线圈 R=0.167 m 且外移到 z=0.56 m、镜像电流 9700 A、中心电流 1100 A**
（总安匝 26 kA，比基线 20 kA 多 30%）。KMAX 原生验证：200 eV 损失 **−44.7%**（197±8 → 109±2 /600，3 种子），
装置默认工况（势垒 + 加热）**−43.2%**，1500 eV 高温工况 **−30.0%**；第一轮方案（中心 R=0.24 + 镜像 ×1.30）是 −27%。
第一轮只改几何、不加电流也有 −15.9%。工具的原始目标函数给不出这些答案（它会给出实测更差的设计），
诊断与修正过程见 [docs/report.md](docs/report.md)。

---

## 目录

```
opt/                      Julia 侧：把 KMAX 装进 FusionConcept L5，并做伴随优化
  Project.toml            环境（[sources] 指向 tools/fusionconcept）
  kmax_case.jl            KMAX 案例、代理目标函数、约束集合（含安匝预算）
  run_optimize.jl         优化入口：基线评估 → L-BFGS（伴随梯度）→ 导出 TOML/CSV/JSON
  emit_candidates.jl      输出候选设计及其代理量，供实测标定
  fit_weights.jl          用实测损失拟合代理权重
  gradcheck.jl            有限差分校验伴随梯度
verify/                   Node 侧：用 KMAX 原生物理做验收
  verify.mjs              多随机种子对比 基线 vs 优化（纯磁约束 / 装置默认 / 1500 eV）
  sweep.mjs               候选设计扫描（多随机种子）
  calibrate.mjs           标定数据采集
  analyze-png.cjs         截图/渲染检查（来自 kmax-sim）
data/                     记录的数据（见下）
tools/
  fusionconcept/          FusionConcept 的 L5 与核心物理（vendored，来源见 tools/fusionconcept/VENDOR.md）
  kmax-physics/           kmax-sim 的 field.js + particles.js 副本（验收用）
docs/report.md            方法、标定、失败案例与结果
```

## 快速开始

环境：Julia 1.12（FusionConcept 原本要求 1.10 系，1.12 下可运行，已在 `tools/fusionconcept` 中实测）、
Node.js ≥ 20（验收脚本无依赖）。

```powershell
# 1) 首次准备（离线也可，依赖已在本机 depot）
julia --project=opt opt/instantiate.jl

# 2) 用 FusionConcept 的伴随优化器跑电流 / 几何两阶段
julia --project=opt -t 4 opt/run_optimize.jl --free=currents --iters=80 --amps=26000
julia --project=opt -t 4 opt/run_optimize.jl --free=geometry --iters=80 --amps=26000 --warm=true

# 3) 用 KMAX 原生物理验收（不启动网页）
node verify/verify.mjs currents 2 6 500
node verify/sweep.mjs
```

## 结果（KMAX 原生 Boris，200 eV，6 s，500 粒子，3 个随机种子，纯磁约束）

| 设计 | ΣI (kA) | B_c (mT) | Rm | 损失 /500 | 相对基线 |
|---|---|---|---|---|---|
| 基线 KMAX | 20.0 | 8.67 | 3.23 | 161.7 ± 5.5 | — |
| 均匀 ×1.15 | 23.0 | 9.97 | 3.23 | 145.3 ± 10.4 | −10.1% |
| 均匀 ×1.30 | 26.0 | 11.27 | 3.23 | 127.0 ± 4.4 | −21.5% |
| 仅镜像线圈 ×1.30 | 24.2 | 9.18 | 3.84 | 134.7 ± 9.3 | −16.7% |
| 仅改几何：中心 R=0.25 | 20.0 | 8.50 | 3.29 | 140.0 ± 7.5 | −13.4% |
| 仅改几何：中心 R=0.25 + 镜像 R=0.17 | 20.0 | 8.35 | 3.52 | 136.0 ± 7.5 | −15.9% |
| 中心 R=0.25 + 均匀 ×1.15 | 23.0 | 9.78 | 3.29 | 123.7 ± 7.6 | −23.5% |
| 中心 R=0.26 + 均匀 ×1.15 | 23.0 | 9.71 | 3.31 | 119.0 ± 7.0 | −26.4% |
| **第二轮采用：中心 R=0.30、镜像 R=0.167 @ z=0.56、镜像 9700 A、中心 1100 A** | 26.0 | 8.85 | 4.49 | **86.0**（2 种子，搜索口径） | **−46.8%** |

> 第二轮最终验收（`verify-opt2.json`，3 种子，6 s，**600 粒子**，与上表口径不同）：
> 纯磁约束 197±8 → **109±2**（**−44.7%**）；装置默认 194±22 → **110±2**（**−43.2%**）；1500 eV 1158±46 → **811±36**（**−30.0%**）。

## 记录的数据 `data/`

| 文件 | 内容 |
|---|---|
| `candidates.csv` | 8 个候选设计的代理量（漂移比、损失锥份额）与规格 |
| `calibration.csv` | 这 8 个候选的原生实测损失（标定用） |
| `sweep.json` | 第一轮 9 个设计 × 3 随机种子的实测结果 |
| `grid2–grid6` | 第二轮五组扫描（几何、电流分配、结构变体），每组带 `.json`/`.csv` |
| `device-opt2.json` / `verify-opt2.json` | **第二轮采用方案**及其原生验收 |
| `optimized-*.toml` / `device-*.json` | 两阶段伴随优化的输出（电流、几何、约束裕度、求解器状态） |
| `convergence-*.csv` | 优化过程迭代记录 |
| `profile-*.csv` | 轴向 B(z) 基线 vs 优化 |
| `verify-*.json` | 原生验收：场指标 + 三个工况的损失/τ/⟨K⟩ |

## 局限

- 代理目标只用轴上的 B(z) 与两个标量（表面漂移 ∝ |∇B|/B²、有界损失锥份额 f_lc）近似真实损失，
  与实测的 R² ≈ 0.93，但仍会与实测排序不一致（尤其是把中间线圈调低、两端调高的“场整形”方案）。
- 验收用 KMAX 网页版的缩放单位（q/m = 1.6×10⁵ C/kg），不是真实离子质量；结论适用于该仿真模型，
  不能直接外推到真实装置。
- 线圈只有刚性的圆形线圈（L5 Fourier 布局里一、二阶谐波固定为圆），没有做非圆线圈或最小 B 位形的搜索。
- 优化器的结果依赖目标权重；本项目的最终采用方案来自“标定扫描 + 原生验收”，
  梯度优化器的直接输出被实测否决并记录在案（见 docs/report.md）。
