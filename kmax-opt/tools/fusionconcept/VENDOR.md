# FusionConcept（vendored 子集）

- **来源**：`FusionConcept-main (4).zip`（解包目录 `FusionConcept-main/`，2026-12-08 的版本）
- **原仓库**：FusionConcept（Julia 1.10 系，`Project.toml` 版本 0.1.0，uuid `b52380da-1b1b-4c20-bf64-dad056ff018a`）

## 本目录保留了什么

| 路径 | 说明 |
|---|---|
| `Project.toml`, `Manifest.toml` | 原样复制 |
| `src/*.jl`（178 个） | FusionConceptStage01 主包源码（含 Physics/Types/IR 等），原样复制 |
| `src/l5/*.jl`（11 个） | L5 线圈/轨道优化模块：`biot_savart_adjoint.jl`（含伴随 VJP）、`boris.jl`、`dynamics_adjoint.jl`（引导中心伴随）、`geometry.jl`（Fourier 布局与制造约束）、`optimizer.jl`（约束 L-BFGS + 增广拉格朗日）、`experiments.jl` 等 |
| `models/baseline`, `models/law_core`, `models/library`, `models/benchmarks` | 预编译工作负载与示例模型所需的 TOML（原 `models/oracles` 9 MB 未复制） |

## 没有保留什么

- `src/l5_full`, `src/l5_3d`, `src/l5_mhd`, `src/l5_neutronics` 等其它子包（数十 MB，含中子数据）未复制；
  本项目的优化只用到 `src/l5`。
- `docs/`, `test/`, `scripts/` 未复制；需要查原始说明时看压缩包里的 `FusionConcept-main/README.md`。

## 运行环境说明

- 上游要求 Julia 1.10 系列；本机为 Julia 1.12.6，可加载并运行（`Pkg.instantiate` 离线成功，
  依赖只有 PrecompileTools 1.2.1）。Manifest 的 `julia_version = "1.10.5"` 会有版本警告，不影响使用。
- 预编译工作负载会读取 `models/baseline/mirror.toml` 与 `models/law_core/capability_c_dt_wall_exchange.toml`，
  所以上面 4 个 models 子目录必须保留，否则 `using FusionConceptStage01` 失败。
- 未改动上游任何物理代码；本项目的 KMAX 适配代码全部在 `opt/` 里。
