# tehua

本仓库包含 **KMAX 磁镜线圈优化** 项目 `kmax-opt`：把 KMAX 磁镜装置接进 FusionConcept 的 L5
线圈/轨道优化栈，用原生全轨道 Boris 仿真验收。共三轮（2026-12-13 / 12-17 / 12-19–20），
最终方案在 200 eV、装置默认加热（55%）工况下把 6 s 损失从 **194.3±21.8 /600 降到 88.0±1.7 /600（−54.7%）**，
1500 eV 高温工况 **−34.2%**。

## 目录

- [`kmax-opt/`](kmax-opt/) —— 完整项目
  - `README.md`：方法、三轮结果表、复现命令
  - `docs/KMAX磁镜优化报告.docx`：**Word 总报告**（三轮完整经过 + 系统性能/可靠性评估）
  - `docs/report.md`：文字版总报告（含 §10 第三轮）
  - `models/kmax_semantic.toml`：**KMAX 语义模型**（G1/G2/G3 声明、守恒合同、端口网络）
  - `docs/semantic_model.md`：语义模型说明与标定
  - `opt/`：Julia 侧（KMAX 案例、伴随梯度优化、标定、约束复核、语义模型校验）
  - `verify/`：Node 侧零依赖验收与搜索脚本（verify / verify3 / sweep / grid2–7 / probe7 / longrun）
  - `data/`：全部记录的数据（扫描结果、优化输出、验收、1 小时 ES 日志、语义模型求解结果）
  - `tools/fusionconcept/`：FusionConcept 子集（vendored，zip 5 2026-12-19，含 `scripts/run.jl`，见 `VENDOR.md`）
  - `tools/kmax-physics/`：KMAX 原生 `field.js` + `particles.js` 副本

## 三轮结果摘要（200 eV，6 s，600 粒子，3 随机种子，heat=0.55）

| 方案 | ΣI | 运行点 | 损失 /600 | 相对基线 |
|---|---|---|---|---|
| 基线 KMAX | 20.0 kA | Vb=12 V, w=0.07 m | 194.3 ± 21.8 | — |
| 第二轮 opt2 | 26.0 kA | Vb=12 V, w=0.07 m | 110.3 ± 2.1 | −43.2% |
| 第二轮 opt2 | 26.0 kA | Vb=60 V, w=0.10 m | 96.0 ± 6.2 | −50.6% |
| 第三轮 opt3 | 26.0 kA | Vb=12 V, w=0.07 m | 109.3 ± 1.5 | −43.7% |
| **第三轮 opt3** | 26.0 kA | **Vb=60 V, w=0.10 m** | **88.0 ± 1.7** | **−54.7%** |

opt3：中心 6 线圈 R=0.30 m、镜像线圈 R=0.167 m @ z=±0.56 m、镜像电流 9633.7 A、
中心电流 1092.5/1092.5/1181.4 A（三对），加热 55%。1500 eV：基线默认 1158±46 → opt3 762±14（−34.2%）。
详见 [`kmax-opt/README.md`](kmax-opt/README.md)、[`kmax-opt/docs/report.md`](kmax-opt/docs/report.md) 和 Word 报告。

## 运行

```powershell
cd kmax-opt
# KMAX 原生验收（Node，无浏览器依赖）
node verify/verify3.mjs
node verify/verify.mjs opt2 3 6 600
# Julia 侧（FusionConcept 伴随优化与约束复核）
julia --project=opt opt/instantiate.jl
julia --project=opt -t 4 opt/run_optimize.jl --free=currents --iters=80 --amps=26000
julia --project=opt -t 4 opt/check_design.jl
# 语义模型（G1/G2/G3 声明、守恒合同、端口网络）
julia --project=opt opt/check_semantic_model.jl
julia --project=opt --startup-file=no tools/fusionconcept/scripts/run.jl ^
  --semantic-input models/kmax_semantic.toml --run-dir data/semantic_kmax ^
  --solve implicit --dt 0.5 --steps 20 --tol 1e-6
```

语义模型（`models/kmax_semantic.toml`，2026-12-20 完成）：3 个状态量、8 个守恒过程、10 个计算过程
（G1 7 / G2 1 / G3 2）、5 个边界、2 个约束，一个含 9 个外部端口的机制子图。
10 s 隐式求解收敛（scaled residual 8.4e-7），能量守恒缺陷 1.5e-7 J，两项工程约束 met。
详见 [`kmax-opt/docs/semantic_model.md`](kmax-opt/docs/semantic_model.md)。
