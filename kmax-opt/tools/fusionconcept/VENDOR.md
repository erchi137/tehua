# FusionConcept（vendored 子集）

- **来源**：`FusionConcept-main (5).zip`（解包目录 `FusionConcept-main/`，2026-12-19 的版本；此前第一/二轮使用 2026-12-08 的 zip 4）
- **原仓库**：FusionConcept（Julia 1.10 系，`Project.toml` 版本 0.1.0，uuid `b52380da-1b1b-4c20-bf64-dad056ff018a`）

## 版本差异（zip 4 → zip 5）与目录内容

zip 5 相对 zip 4：新增 40 个文件、修改 156 个、删除 0 个（逐文件 SHA-256 对比）。
新增内容集中在语义搜索/Stage v51 测试、M7-D 边界文档（`Limitations.md`）与 L5 提名脚本；
`src/l5/` 中**只有 `bridge.jl` 有改动**（56790 → 56998 字节）——本项目的 L5 线圈优化/伴随梯度/几何约束内核没有变化。
vendored 子集已更新到 zip 5：337 个文件、6.65 MB。

| 路径 | 说明 |
|---|---|
| `Project.toml`, `Manifest.toml` | 原样复制 |
| `src/*.jl`（顶层 178 个） | FusionConceptStage01 主包源码（含 Physics/Types/IR 等），原样复制 |
| `src/l5/*.jl`（11 个） | L5 线圈/轨道优化模块：`biot_savart_adjoint.jl`（含伴随 VJP）、`boris.jl`、`dynamics_adjoint.jl`（引导中心伴随）、`geometry.jl`（Fourier 布局与制造约束）、`optimizer.jl`（约束 L-BFGS + 增广拉格朗日）、`experiments.jl` 等 |
| `src/<其它子包>/*.jl`（共 311 个 .jl） | `src/l5_full`、`l5_3d`、`l5_mhd`、`l5_neutronics` 等子包的源码（仅 .jl；未复制数百 MB 的核数据/中子数据文件） |
| `models/baseline`, `models/law_core`, `models/library`, `models/benchmarks` | 预编译工作负载与示例模型所需的 TOML（原 `models/oracles` 9 MB 未复制） |
| `scripts/`（155 个文件，2.25 MB） | FusionConcept zip 5 的求解入口 `run.jl` 与配套脚本，原样复制；`tools/fusionconcept/scripts/run.jl --semantic-input ...` 可直接运行 `models/kmax_semantic.toml` |

## 运行环境说明

- 上游要求 Julia 1.10 系列；本机为 Julia 1.12.6，可加载并运行（`Pkg.instantiate` 离线成功，
  依赖只有 PrecompileTools 1.2.1）。Manifest 的 `julia_version = "1.10.5"` 会有版本警告，不影响使用。
- 预编译工作负载会读取 `models/baseline/mirror.toml` 与 `models/law_core/capability_c_dt_wall_exchange.toml`，
  所以上面 4 个 models 子目录必须保留，否则 `using FusionConceptStage01` 失败。
- 更新到 zip 5 后首次加载重新预编译约 610 s（此前 zip 4 约 200–374 s）。
- 未改动上游任何物理代码；本项目的 KMAX 适配代码全部在 `opt/` 里。
- 新版 FusionConcept 的约束复核输出见 `data/new-system-check.txt`（`opt/check_design.jl`）。
