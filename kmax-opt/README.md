# kmax-opt —— 用 FusionConcept 优化 KMAX 磁镜线圈

把 `kmax-sim` 里的 KMAX 8 线圈磁镜装置，接进 FusionConcept 的 L5 线圈/轨道优化栈
（Fourier 线圈参数化 + 伴随梯度 + 制造几何约束），用它的优化器搜索线圈电流与几何，
再用 KMAX 原生的全轨道 Boris 仿真（与网页版同一份 `field.js` / `particles.js`）做验收。
共三轮：第一轮（2026-12-13）接入 + 目标函数标定，第二轮（2026-12-17）原生在环的几何/电流扫描，
第三轮（2026-12-19/20）新版 FusionConcept 下的势垒/加热联合优化（约 1 小时 ES 搜索）。

**最终方案（opt3）**：中心 6 线圈 R=0.30 m、镜像线圈 R=0.167 m @ z=±0.56 m、镜像电流 9633.7 A、
中心电流 1092.5/1092.5/1181.4 A（三对），势垒 Vb=60 V、宽度 w=0.10 m，加热固定 55%，总安匝 26 kA（基线 20 kA）。
KMAX 原生验收（200 eV、6 s、600 粒子、3 种子、含势垒与加热）：

| 方案 | 损失 /600 | 相对基线 |
|---|---|---|
| 基线（Vb=12, w=0.07, 默认加热） | 194.3 ± 21.8 | — |
| opt2（第二轮）@ 默认运行点 | 110.3 ± 2.1 | −43.2% |
| opt3（第三轮）@ 默认运行点（只换线圈） | 109.3 ± 1.5 | −43.7% |
| opt3 @ 优化运行点（Vb=60, w=0.10） | **88.0 ± 1.7** | **−54.7%** |

1500 eV 高温工况：基线默认 1158 ± 46 → opt3 762 ± 14（**−34.2%**）。详见 [docs/report.md](docs/report.md)。

> 注：三轮的口径不完全相同——第一/二轮搜索是纯磁约束（Vb=0、加热关，500 粒子 6 s）；
> 第三轮是装置默认加热 55%、600 粒子 6 s。不同口径的数字不要直接相减，报告里分别列出。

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
  check_design.jl         用新版 FusionConcept 的几何约束与场核复核 opt3
  check_semantic_model.jl 解析语义模型并校验机制端口网络
models/kmax_semantic.toml KMAX 语义模型（G1/G2/G3、守恒合同、端口网络）
verify/                   Node 侧：用 KMAX 原生物理做验收与搜索
  verify.mjs              多随机种子对比 基线 vs 优化（纯磁约束 / 装置默认 / 1500 eV）
  verify3.mjs             第三轮析因验收（线圈 × 运行点，200/1500 eV）
  sweep.mjs, grid2–grid7  第一/二轮的候选扫描
  probe7.mjs              势垒/加热/安匝/倾斜 探针
  longrun.mjs             第三轮 1 小时联合优化（势垒 w/Vb + 线圈参数）
  calibrate.mjs           标定数据采集
data/                     记录的数据（见 data/README.md）
tools/
  fusionconcept/          FusionConcept 的 L5 与核心物理（vendored，来源见 VENDOR.md，2026-12-19 zip 5）
  fusionconcept/scripts/  FusionConcept 求解入口 run.jl（zip 5 原样复制，2.25 MB）
  kmax-physics/           kmax-sim 的 field.js + particles.js 副本（验收用）
docs/report.md            方法、标定、失败案例、三轮结果与系统评估
docs/semantic_model.md    KMAX 语义模型（G1/G2/G3、守恒合同、端口网络）说明
docs/KMAX磁镜优化报告.docx  Word 版总报告
```

## 快速开始

环境：Julia 1.12（FusionConcept 原本要求 1.10 系，1.12 下可运行）、Node.js ≥ 20（验收脚本无依赖）。

```powershell
# 1) 首次准备（离线也可，依赖已在本机 depot）
julia --project=opt opt/instantiate.jl

# 2) 用 FusionConcept 的伴随优化器跑电流 / 几何两阶段
julia --project=opt -t 4 opt/run_optimize.jl --free=currents --iters=80 --amps=26000
julia --project=opt -t 4 opt/run_optimize.jl --free=geometry --iters=80 --amps=26000 --warm=true

# 3) 原生验收与搜索
node verify/verify.mjs opt2 3 6 600
node verify/verify3.mjs
node verify/longrun.mjs 3300
```

## 三轮搜索轨迹（200 eV、6 s、500 粒子、2–3 个固定种子）

| 轮次 | 采用方案 | ΣI (kA) | Bc (mT) | Rm | 损失 /500 |
|---|---|---|---|---|---|
| 基线 | — | 20.0 | 8.67 | 3.23 | 161.7 ± 5.5（3 种子） |
| 第一轮 | 中心 R 0.24，镜像 R 0.18 @ z=0.52，镜像 9100 / 中心 1000 A | 24.2 | 9.07 | 3.89 | 118.0 ± 4.0 |
| 第二轮 | 中心 R 0.30，镜像 R 0.167 @ z=0.56，镜像 9700 / 中心 1100 A | 26.0 | 8.85 | 4.49 | 86.0（85/87） |
| 第三轮 | 第二轮几何 + 电流微调（9634/1092/1181 A）+ Vb=60 V, w=0.10 m | 26.0 | 9.13 | 4.33 | 见上（含加热，600 粒子口径） |

第一轮第二轮的历史扫描数据（含 uniform、仅几何、仅镜像、安匝重分配等 40+ 设计）在 `data/sweep.json`、`data/grid2–7`。

## 记录的数据 `data/`

| 文件 | 内容 |
|---|---|
| `candidates.csv` / `calibration.csv` | 8 个候选的代理量与原生实测损失（标定用） |
| `sweep.json` | 第一轮 9 个设计 × 3 随机种子的实测结果 |
| `grid2–grid6` | 第二轮五组扫描，每组带 `.json`/`.csv` |
| `longrun.csv` / `longrun-best.json` | 第三轮 1 小时 ES 的逐次评估与最优参数 |
| `device-opt2.json` / `device-opt3.json` | 第二轮、第三轮采用方案（线圈 + 运行点） |
| `verify-opt2.json` / `verify-opt3.json` | 原生验收（三工况 / 析因表） |
| `optimized-*.toml` / `convergence-*.csv` / `profile-*.csv` | 两阶段伴随优化的输出与轴向剖面 |
| `new-system-check.txt` | 新版 FusionConcept 对 baseline/opt2/opt3 的场指标与约束裕度 |
| `semantic_kmax/result.toml` / `semantic_kmax_100s/result.toml` | 语义模型 10 s / 100 s 求解与守恒审计结果 |

## 语义模型（G1/G2/G3 声明、守恒合同、端口网络）

`models/kmax_semantic.toml` 把 opt3 写成 FusionConcept 语义模型：3 个状态量（等离子体热能、粒子库存、壁热）、
8 个守恒过程、10 个计算过程（G1 7 / G2 1 / G3 2）、5 个边界、2 个工程约束，
以及一个包含 9 个外部端口的机制子图 `kmax_plasma_confinement`。
能量合同覆盖 6 条 `process:store` 贡献，粒子合同覆盖端部损失/壁损失/回填 3 条贡献。

```powershell
julia --project=opt opt/check_semantic_model.jl
julia --project=opt --startup-file=no tools/fusionconcept/scripts/run.jl ^
  --semantic-input models/kmax_semantic.toml --run-dir data/semantic_kmax ^
  --solve implicit --dt 0.5 --steps 20 --tol 1e-6
```

实测：隐式解 20 步收敛（scaled residual 8.44e-7）；能量账本 `balance_defect_J = 1.48e-7`（相对尺度 22.11 J），
粒子账本 `computed`，两项约束 `met`。它是原生 Boris 验收之外的语义层审计/编辑入口，
0D 损失率在 200 eV 运行点由原生数据标定，不能替代原生仿真。详见 [docs/semantic_model.md](docs/semantic_model.md)。

## 局限

- 代理目标只用轴上的 B(z) 与两个标量（表面漂移 ∝ |∇B|/B²、有界损失锥份额 f_lc）近似真实损失，
  与实测的 R² ≈ 0.93，但仍会与实测排序不一致；梯度优化器的直接输出因此被实测否决。
- 验收用 KMAX 网页版的缩放单位（q/m = 1.6×10⁵ C/kg），不是真实离子质量；结论适用于该仿真模型，
  不能直接外推到真实装置。
- 线圈只有刚性的圆形线圈，镜像倾斜实测会显著变差（probe7），未做非圆线圈或最小 B 位形搜索。
- 第三轮的势垒 Vb 取到了仿真滑块上限 60 V；势垒是理想双高斯模型，没有电源/鞘层/约束代价。
- opt2/opt3 在线圈能量和壁间隙上超出了第一轮 L5 制造约束里人为设定的限值（见 `data/new-system-check.txt`），
  这是“原生在环搜索”与“工具约束”脱钩造成的，报告 §6 中讨论。
