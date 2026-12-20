# KMAX 语义模型（FusionConcept G1/G2/G3 声明）

本文件把 kmax-opt 的 opt3 装置写成一个 FusionConcept 可解析、可求解、可做守恒与端口审计的
**0D 集总语义模型**：

- 模型：`models/kmax_semantic.toml`
- 解析/端口校验脚本：`opt/check_semantic_model.jl`
- 求解入口：`tools/fusionconcept/scripts/run.jl`（FusionConcept zip 5 原样 vendored）
- 结果目录：`data/semantic_kmax/result.toml`（10 s 轨迹）、`data/semantic_kmax_100s/result.toml`（100 s 轨迹）

> 这是**语义层**的 KMAX 模型：用 G1/G2/G3 声明描述“有哪些状态量、守恒过程、边界、驱动、约束与外部端口”，
> 用可审计的守恒合同检查能量/粒子账本。它不是原生全轨道 Boris 仿真的替代品——原生仿真仍是
> `tools/kmax-physics/` + `verify/` 的验收基准；两套模型的关系见 §5。

## 1. 设计（opt3 装置与运行点）

采用 `data/device-opt3.json` 的线圈与运行点：

| 量 | 值 |
|---|---|
| 中心 6 线圈 | R=0.30 m，z=±0.08/0.25/0.42 m，I=1092.4765 A（内侧一对 1181.3902 A） |
| 镜像 2 线圈 | R=0.167 m，z=±0.56 m，I=9633.6568 A |
| 真空室 / 损失面 | r=0.14 m / \|z\|=0.68 m |
| 中心场 / 喉部场 / 镜比 | 9.105 mT / 39.712 mT / 4.36（新版 FusionConcept 复核） |
| 运行点 | Vb=60 V，势垒宽度 w=0.10 m，ECH 幅度 0.55，T0=200 eV |

语义模型是一个归一化的 1 m³ 集总等离子体单元（密度 n=1e18 m^-3，粒子数 N=1e18），
热容 C = 3 n k_B V = 4.141947e-5 J/K，T0=200 eV 对应 E0=96.131 J。
（kmax-sim 的 T0 是速度分量方差参数，⟨K⟩≈3T0=600 eV；语义温度 200 eV 经 C=3Nk_B 对应每粒子 600 eV，二者一致。）

## 2. G1 / G2 / G3 声明

### G1 —— 物理机制、方程与守恒
状态量（stores，3 个）：
- `plasma_thermal_energy`（热，J，C=4.141947e-5 J/K，温度域 1e5–5e7 K，初值 96.131 J）
- `plasma_particle_inventory`（粒子库存，1，初值 1e18）
- `wall_thermal_energy`（壁热能，J，初值 0）

守恒过程（conserved_processes，8 个）：

| 过程 | 平衡类型 | 方程（速率） | 边界/去向 |
|---|---|---|---|
| `kmax_ech_heating` | external_boundary | P_ECH = P0·amplitude = 0.0963636·0.55 W | `kmax_ech_heater` → 等离子体热能 |
| `kmax_end_loss_energy` | external_boundary | E·exp(−Vb/T_eV·w/w_ref)/τ_end | 等离子体热能 → `kmax_mirror_end_loss` |
| `kmax_end_loss_particles` | external_boundary | N·exp(−Vb/T_eV·w/w_ref)/τ_end | 粒子库存 → `kmax_mirror_end_loss` |
| `kmax_wall_loss_energy` | internal_exchange | E·k_wall·(T/T_ref)^1.6 | 等离子体热能 → 壁热能 |
| `kmax_wall_loss_particles` | external_boundary | N·k_wall·(T/T_ref)^1.6 | 粒子库存 → `kmax_radial_wall_loss` |
| `kmax_makeup_particles` | external_boundary | R_feed = 2.4445e16 s^-1 | `kmax_makeup_material` → 粒子库存 |
| `kmax_makeup_thermal_energy` | external_boundary | R_feed·ε_feed = 2.158 W | `kmax_makeup_material` → 等离子体热能 |
| `kmax_wall_heat_out` | external_boundary | E_wall·k_cool（τ=10 s） | 壁热能 → `kmax_wall_heat_sink` |

计算过程（computed_processes，10 个；按层：G1 7 个、G2 1 个、G3 2 个）：
- G1：`kmax_temperature_eV`（T_K→eV）、`kmax_barrier_width_ratio`（w/w_ref）、
  `kmax_barrier_transmission`（exp(−Vb/T_eV·w/w_ref)）、`kmax_end_loss_rate_coefficient`、
  `kmax_wall_temperature_ratio`、`kmax_wall_drift_factor`（(T/T_ref)^1.6）、`kmax_wall_loss_rate_coefficient`
- G2：`kmax_mirror_ratio_value`（B_throat/B_center = 4.36）
- G3：`kmax_ech_heating_power`（P0·amplitude = 0.053 W）、`kmax_makeup_thermal_power`（R_feed·ε_feed）

### G2 —— 空间、边界与场源
- 区域（regions，2 个）：`plasma`（归一化 1 m³ 集总中心单元，标注真实几何 r≤0.14 m、\|z\|≤0.68 m、600 粒子）、`wall`（集总壁/限制器吸收区）。
- 场源参数：`kmax_center_field_T`、`kmax_throat_field_T`、`kmax_mirror_ratio_value`、线圈半径/位置/电流（R、z、I）等。
- 边界（boundaries，5 个）：

| 边界 | 类型 | 类别 | 方向 sign | 含义 |
|---|---|---|---|---|
| `kmax_ech_heater` | power | electric_input | −1 | ECH 微波驱动输入 |
| `kmax_mirror_end_loss` | material | thermal_particle_end_loss | +1 | 开放磁镜端（\|z\|>0.68 m）粒子+能量流出 |
| `kmax_radial_wall_loss` | material | thermal_particle_wall_loss | +1 | 真空室壁（r>0.14 m）径向粒子流出 |
| `kmax_makeup_material` | material | material | −1 | 理想粒子回填/补充（粒子 + 热能流入） |
| `kmax_wall_heat_sink` | power | heat_output | +1 | 壁冷却热沉 |

### G3 —— 驱动、控制与工程网络
- ECH 驱动：`kmax_heating_amplitude`（0.55）与 `kmax_ech_power_per_amplitude_W`（0.0963636 W）→ 0.053 W；
- 势垒电极：`kmax_barrier_voltage_eV`（60 eV）与 `kmax_barrier_width_m`（0.10 m，经 `kmax_barrier_width_ratio` 进入透射率）；
- 粒子回填：固定补充率 2.4445e16 s^-1，每粒子带回 551 eV（8.828e-17 J）；
- 壁冷却：τ=10 s。
（本版本为静态驱动参数；镜像里那套动态传感器/执行器链未加入，见 §5。）

## 3. 守恒合同（physical_task）

- **能量合同** `system_energy_contract`：`complete_boundary = true`；required_contributions 6 条：
  `kmax_ech_heating:plasma_thermal_energy`、`kmax_end_loss_energy:plasma_thermal_energy`、
  `kmax_wall_loss_energy:plasma_thermal_energy`、`kmax_wall_loss_energy:wall_thermal_energy`、
  `kmax_makeup_thermal_energy:plasma_thermal_energy`、`kmax_wall_heat_out:wall_thermal_energy`。
  库存所有者：`plasma_thermal_energy`、`wall_thermal_energy`。
- **物料（粒子）合同**：`material_inventories = ["plasma_particle_inventory"]`；
  required_material_contributions 3 条：端部损失 `kmax_end_loss_particles`、壁损失 `kmax_wall_loss_particles`、
  回填 `kmax_makeup_particles`。
- **边界分类/用途**：boundary_categories（electric/material/heat）、boundary_uses（input/loss）、
  absent_boundary_categories（mechanical）。
- **工程约束**：`kmax_temperature_limit`（T_eV ≤ 1500 eV，来源：kmax-sim 初温滑块上限）、
  `kmax_mirror_ratio_floor`（Rm ≥ 2.0）。
- missing_physics 中明确列出 9 条未覆盖项（静态外场、0D 有效损失率、指数势垒近似、ECH 恒定功率近似、
  温度经验幂律、固定回填、1 m³ 归一化、未与实验数据对照等）。

## 4. 端口网络

`mechanism_subgraphs` 只有一个机制 `kmax_plasma_confinement`（required_conditions = ["prescribed confining field"]），
包含 3 个 stores、8 个 conserved_processes、10 个 computed_processes、24 个参数、5 个边界。
经 `declared_mechanism` 校验得到 **9 个外部端口**（7 个边界端口 + 2 个约束诊断端口）：

| 方向 | 角色 | 量 | 端口 |
|---|---|---|---|
| boundary | ECH power energy in | power | boundary:kmax_ech_heater |
| boundary | end-loss energy out | material | boundary:kmax_mirror_end_loss |
| boundary | end-loss particle inventory out | material | boundary:kmax_mirror_end_loss |
| boundary | makeup particle inventory in | material | boundary:kmax_makeup_material |
| boundary | makeup thermal energy in | material | boundary:kmax_makeup_material |
| boundary | radial wall particle inventory out | material | boundary:kmax_radial_wall_loss |
| boundary | wall heat rejection out | power | boundary:kmax_wall_heat_sink |
| constraint | plasma temperature diagnostic | value | constraint:kmax_temperature_limit |
| constraint | mirror ratio diagnostic | value | constraint:kmax_mirror_ratio_floor |

校验结果：`ports=9, dependencies=18`（`opt/check_semantic_model.jl`）。

## 5. 参数标定（来自原生验证数据）

| 参数 | 值 | 来源 |
|---|---|---|
| B_c / B_t | 9.105 mT / 39.712 mT | 新版 FusionConcept 复核（`data/new-system-check.txt`） |
| n0 / V / C | 1e18 m^-3 / 1 m³ / 4.141947e-5 J/K | 归一化 1 m³ 单元；C=3n k_B V |
| T0 / E0 | 200 eV / 96.131 J | 初温；E0=C·T0 |
| 端部损失率 | 67.3/(600·6)=0.01869 s^-1 | `verify-opt3.json` opt3@新运行点（200 eV，heat=0.55） |
| 壁损失率 | 20.7/(600·6)=0.005751 s^-1 | 同上 |
| τ_end 基准 | 38.58 s | 使 exp(−60/200)/τ0 = 0.01869 s^-1 |
| 壁漂移幂律指数 | 1.6 | 200 eV 与 1500 eV 两组壁损失率拟合的经验值 |
| 回填率 | 2.4445e16 s^-1 | N0×(端部+壁损失率) |
| 回填每粒子能量 | 551 eV = 8.828e-17 J | opt3@新运行点稳态 ⟨K⟩ |
| ECH 功率 | 0.053 W | 由原生 ECH 事件率 45 s^-1×0.55、σ=0.42×amp、|z|>0.34 区占比约 1/4 估算 |

## 6. 求解与守恒审计结果

运行（10 s，20 步，隐式欧拉，dt=0.5 s）：

```
julia --project=opt --startup-file=no tools/fusionconcept/scripts/run.jl ^
  --semantic-input models/kmax_semantic.toml --run-dir data/semantic_kmax ^
  --solve implicit --dt 0.5 --steps 20 --tol 1e-6
```

- 状态：3 个微分状态（粒子库存、热、壁热），3 个残差；`implicit_euler status=converged, completed steps=20, scaled residual=8.44e-7`。
- t=10 s：E=94.594 J（T=196.8 eV）、N=9.9674e17、E_wall=3.3547 J。
- t=100 s（200 步）：E=91.453 J（T=190.3 eV）、N=1.00555e18、E_wall=4.8646 J；`scaled residual=9.92e-7`。
- `semantic_reference.system_energy`：`status=computed`，`initial_inventory_J=96.131`，
  `final_inventory_J=97.9488`，`balance_defect_J=1.48e-7`（相对平衡尺度 22.11 J 约 6.7e-9），
  `inventories_balance="within_tolerance"`，`operating_regime="non_steady_transient"`。
- `semantic_reference.material_ledger`：`status=computed`，粒子库存变化 −3.257e15；
  端部损失 1.911e17、壁损失 5.658e16、回填 2.444e17（10 s 窗口，与贡献要求一致）。
- `semantic_reference.engineering_constraints`：两项约束 `status="met"`（T=200.0 eV ≤1500；Rm=4.36 ≥2）。
- `semantic_reference.status="computed"`，`result_status="not_evaluated"`：因为任务没有声明聚变增益/净能量目标，
  这是预期的（它不是电厂设计任务，而是约束/守恒/端口验证任务）。
- `physical_constraint_status="not_declared"`：物理约束（如 Q、E_net）未声明；工程约束已单独给出 `met`。

**与原生仿真的关系**：原生 kmax-sim（全轨道 Boris）给出的是装置物理基准；本语义模型是 0D 有效模型，
用于 FusionConcept 的声明式编辑、守恒合同和端口审计，其损失率在 200 eV 运行点用原生数据标定，
但不能替代原生验收。若要把它用于语义搜索，需要提供符合新版 `Limitations.md` 政策的公开实验数据锚点
（目前没有；模型自身已在 `missing_physics` 中声明）。

## 7. 文件清单

- `models/kmax_semantic.toml` — 语义模型
- `opt/check_semantic_model.jl` — 解析 + 机制端口校验脚本
- `data/semantic_kmax/result.toml` — 10 s 求解与守恒报告
- `data/semantic_kmax_100s/result.toml` — 100 s 求解结果
- `tools/fusionconcept/scripts/run.jl` — vendored 求解入口（zip 5）
