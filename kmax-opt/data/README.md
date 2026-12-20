# data —— 记录的数据

所有数值都可用 README 的复现命令重新生成；这里保留的是各轮运行的结果。

## 语义模型（2026-12-20）

| 文件 | 说明 |
|---|---|
| `semantic_kmax/result.toml` | `models/kmax_semantic.toml` 的 10 s（20 步，dt=0.5 s）隐式求解结果，含 `semantic_reference` 守恒/物料/约束报告 |
| `semantic_kmax_100s/result.toml` | 同模型 100 s（200 步）结果；E=91.453 J → T=190.3 eV，壁能 4.8646 J |
| `semantic_probe/result.toml` | 用仓库自带 `capability_c_dt_wall_exchange.toml` 做管道连通性检查的探针结果 |

模型、G1/G2/G3 结构、端口网络与标定说明见 `docs/semantic_model.md`。

## 第三轮（2026-12-19/20，新版 FusionConcept + 势垒/加热联合优化）

| 文件 | 说明 |
|---|---|
| `device-opt3.json` | **最终采用方案**：opt2 几何 + 电流微调（9634/1092/1181 A），运行点 Vb=60 V、w=0.10 m、加热 55% |
| `verify-opt3.json` | 析因验收：baseline / opt2 / opt3 × 默认/新运行点，200 eV 与 1500 eV（3 种子，6 s，600 粒子，heat=0.55） |
| `longrun.csv` | 1 小时原生在环 (1+1)-ES 的逐次评估（42 次；列含种子损失、⟨K⟩、Bc、Rm、电流、Vb、w） |
| `longrun-best.json` | 搜索最优参数与 3 种子损失（74/68/80） |
| `new-system-check.txt` | 新版 FusionConcept `manufacture` 对 baseline/opt2/opt3 的场指标与约束裕度 |

探针结果（势垒/加热/安匝/倾斜）由 `verify/probe7.mjs` 复现；关键数值写入 `docs/report.md` §10.2 与 Word 报告。

## 第二轮（2026-12-17）

| 文件 | 说明 |
|---|---|
| `device-opt2.json` | 第二轮采用方案：中心 R=0.30、镜像 R=0.167、镜像 z=0.56、镜像电流 9700 A、中心 1100 A（ΣI=26 kA） |
| `verify-opt2.json` | 第二轮采用方案的原生验收（3 工况 × 3 种子，6 s，600 粒子） |
| `grid2.json` | 26 kA 预算下几何/电流粗扫（13 个设计 × 2 种子） |
| `grid3.json` | 中心半径 × 镜像半径 × 镜像位置全因子（24 个设计） |
| `grid4.csv`/`grid4.json` | 最佳几何上的电流分配细调（18 个设计） |
| `grid5.csv`/`grid5.json` | 半径/镜像位置细网格 + 镜像半径下限敏感性（18 个设计） |
| `grid6.csv`/`grid6.json` | 结构变体：中心线圈排布缩放、混合半径、电流微调（12 个设计） |
| `grid7.mjs`（无数据文件） | 滑块上限（9000 A）内的等效设计对照：9000/1333 → 95.5，9700/1100 → 86.0 |

搜索口径：200 eV 纯磁约束，6 s，500 粒子，2 个随机种子（与 `sweep.json` 同口径，可直接比较）。

## 第一轮（2026-12-13）

| 文件 | 说明 |
|---|---|
| `device-best.json` | 第一轮采用方案：中心线圈 R=0.24 m，镜像线圈电流 9100 A，中心 1000 A（z 不变） |
| `verify-best.json` | 该方案的原生验收：三个工况 × 2 随机种子（6 s，600 粒子） |
| `candidates.csv` | 8 个标定候选：`name, drift_ratio, f_lc, spec`（spec 为 `z:R:I|...`） |
| `calibration.csv` | 同一批候选的原生实测损失（200 eV，8 s，600 粒子，1 种子） |
| `sweep.json` | 9 个设计 × 3 种子（200 eV，6 s，500 粒子，纯磁约束）的实测损失与场指标 |

## 伴随优化的直接输出（作为反例/诊断记录）

| 文件 | 说明 |
|---|---|
| `optimized-currents.toml`、`device-currents.json`、`convergence-currents.csv`、`profile-currents.csv` | 标定目标 + 26 kA 预算下的电流阶段结果（代理目标 3.03→2.61） |
| `optimized-geometry.toml`、`device-geometry.json`、`convergence-geometry.csv`、`profile-geometry.csv` | 在上面的基础上放开几何（z ±0.10 m、R ±0.05 m）的热启动结果 |
| `verify-currents.json` | 对 `device-currents.json` 的原生验收：200 eV 纯磁约束 **+9.4%**（变差）。这是“代理最优 ≠ 原生最优”的直接证据 |

## 各文件的口径

- 损失数：`lossTotal`（端部+径向）每 500 或 600 个粒子在 6 s / 8 s 内的累计次数；`损失率 = lossTotal/(t·N)`。
- 场指标由 `computeB` 或 L5 的 `prepare_field` 在轴上取值：B_c = B(z=0)，B_t = max_{|z|≤0.68} B(z)，Rm = B_t/B_c。
- 随机种子：`20261213 + 1013·k`，同一批次内基线与优化共用同一种子，保证配对比较。
