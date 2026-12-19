# tehua

本仓库包含 **KMAX 磁镜线圈优化** 项目 `kmax-opt`：把 KMAX 磁镜装置接进 FusionConcept 的 L5
线圈/轨道优化栈，用原生全轨道 Boris 仿真验收，两轮优化后把 200 eV 粒子的 6 s 损失降低约 44%。

## 目录

- [`kmax-opt/`](kmax-opt/) —— 完整项目
  - `README.md`：方法、结果表、复现命令
  - `docs/report.md`：详细报告（目标函数标定、失败案例、两轮优化）
  - `opt/`：Julia 侧（KMAX 案例、伴随梯度优化、标定）
  - `verify/`：Node 侧零依赖验收脚本（原生 Boris 仿真）
  - `data/`：全部记录的数据（扫描结果、优化输出、验收）
  - `tools/fusionconcept/`：FusionConcept L5 子集（vendored，来源见 `VENDOR.md`）
  - `tools/kmax-physics/`：KMAX 原生 `field.js` + `particles.js` 副本

## 结果摘要

| 方案 | 总安匝 | 200 eV 损失（/600，3 种子） |
|---|---|---|
| 基线 KMAX | 20.0 kA | 197 ± 8 |
| 第一轮 | 24.2 kA | −27% |
| **第二轮（采用）** | 26.0 kA | **109 ± 2（−44.7%）** |

采用方案：中心 6 线圈 R=0.30 m、镜像线圈 R=0.167 m @ z=±0.56 m、镜像电流 9700 A、中心电流 1100 A。
装置默认工况（势垒 12 V + 末端加热 55%）损失 −43.2%，1500 eV 高温工况 −30.0%。详见
[`kmax-opt/README.md`](kmax-opt/README.md) 与 [`kmax-opt/docs/report.md`](kmax-opt/docs/report.md)。

## 运行

```powershell
cd kmax-opt
# KMAX 原生验收（Node，无浏览器依赖）
node verify/verify.mjs opt2 3 6 600
# Julia 侧（FusionConcept 伴随优化）
julia --project=opt opt/instantiate.jl
julia --project=opt -t 4 opt/run_optimize.jl --free=currents --iters=80 --amps=26000
```
