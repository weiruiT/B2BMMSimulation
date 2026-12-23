# B2B Micromegas 模拟

**[Reference 抽样库 V1](docs/RESPONSE_LIBRARY_V1.md)**　已建立可独立加载的 PILOT 数据包，包含四组 π⁻ / μ⁻ 入射条件、480 条雪崩记录和离子模板。支持按 PID、动量、θ、φ 查询，以及 ROOT 输出和 Python 采样接口。正式离子和 HEED 角度生产命令见该文档。[结果目录整理方案](docs/RESULTS_REORGANIZATION.md)。

**[正离子归一化模板与快速模拟](docs/ION_TEMPLATE.md)**　六条已有雪崩的离线先导研究及 Level 1 可选 `--ion-template` 模式。正式分层训练与独立留出计划已生成。

**[离线正离子与总感应电流](docs/AR_ION_PROXY.md)**　Phase 5 的 `--argon` 使用纯 Ar 中 Ar⁺ 的场依赖迁移率近似。已重放一条 B 面完整单电子雪崩，并与同源电子电流相加。保留 Level 1 收集代理和旧 TEST_ONLY 模式。真实混合气迁移率尚待验证。

**[Level 1 离线快速模拟](docs/LEVEL1.md)**　从既有 π⁻ 或 μ⁻ HEED 库抽取 A/B 配对径迹，恒速漂移后抽取含零有效增益，生成理想 CR-RC 波形和 16 个公共时钟采样点。入口为 `bash scripts/run_level1.sh --beam pi0 --output results/07_verification/my_level1`。使用新输出目录，仅读取历史数据。结果属于收集电荷代理。

**Phase 5 前置研究（Reference 3 mm）**　[验收报告、图表及 WSL 命令](docs/PHASE5_PRELIBRARY_REPORT.md) · [事前判据](docs/PHASE5_CRITERIA.md) · [独立源码](phase5/) · [数据字段](docs/data_schema.md#phase-5)。本轮使用 AB 双面 760 V、3500 V/cm，直接核验历史场图哈希。0.20 mm 为候选漂移参考面。单电子验证入口 `phase5/plan.py` 默认只列计划。正式建库尚待物理验收。

项目使用 ANSYS SOLID123 基底场合成指定工作电势。Phase 0 统一配置、单位、场图验收与回归。Phase 1 增加独立 Magboltz 宏观输运、连续单电子雪崩观察、透网/增益/时间统计与 HV、Ed、深度扫描。保留原有 HEED 共同入射径迹配对模型。事件数据保存为 CSV 和 ROOT TTree。

当前研究使用 Reference 3 mm 简化几何。见 [电子感应、理想读出与波形抽样](docs/REFERENCE_READOUT.md)。独立信号构建保留原生产源码，已有 π⁻ 波形可通过 `bash scripts/replay_reference_readout.sh 新输出目录` 在 hep_env 中回放。H32 暂停。混合气正离子、动态 Ge、分立 Pad 和实测前端响应尚未纳入。

阅读：[Phase 0/1 交付报告](docs/PHASE0_PHASE1_REPORT.md) · [物理设计](docs/physics_design.md) · [源码架构](docs/architecture.md) · [坐标和单位](docs/coordinates_and_units.md) · [数据结构](docs/data_schema.md) · [验收证据](docs/VALIDATION.md) · [维护约定](AGENTS.md)。

## 在 Ubuntu WSL 中运行

运行脚本会探测 Python、ROOT/PyROOT 和 Garfield++，并自动调用 CMake 编译。本机验证环境为 Conda `hep_env`，ROOT 与 PyROOT 均为 6.38.04，Garfield++ CMake 包为 0.3，安装在 `~/garfieldpp/install`。

```bash
cd ~/workplace/B2BMM_Simulation
bash scripts/run_validation.sh
```

默认从每面漂移区中点注入 100 个单电子。每次运行在 `results/<category>/<run_id>/` 下保存工作点场图、输入和源码哈希、探针、事件、电子端点、统计、ROOT 文件与日志。运行成功时 `run_status.json` 写入 `completed`，失败时记录退出码及失败阶段。完整验收条目见 [校验说明](docs/VALIDATION.md)。

| 环境变量 | 用途 |
|---|---|
| `B2B_EVENTS` | 每面的初始电子数，默认 `100` |
| `B2B_START_MODE` | `mid_drift` 默认中点；`drift` 阴极内侧 10 μm；`mesh` 网外包络上游 50 μm；`amp_entry` 放大区统计面；`depth` 自定义局部漂移深度 |
| `B2B_DRIFT_FRACTION` | `depth` 模式，从网外包络向阴极的距离/漂移间隙，默认 0.5，必须严格位于上游统计面与阴极之间 |
| `B2B_ACTIVE_SIDES` | `AB` 默认双面独立注入；`A` 或 `B` 单面。关闭侧实际 HV/Ed 由 `B2B_OFF_HV`、`B2B_OFF_ED` 指定（默认两者均 0，即网丝和阴极接地，不表示浮置电极） |
| `B2B_OUTPUT_LEVEL` | `summary` 事件表；`standard`（默认）事件表与全部端点；`debug` 另外保存初始电子 callback 路径。不保存所有子代的全路径 |
| `B2B_SEED_A`、`B2B_SEED_B` | 注入及碰撞随机数种子，默认 20261202/20261203 |
| `B2B_DEFAULTS_FILE` | 选择经 `config/defaults.py` 严格解析的默认配置；每次运行保存不可混用的快照，生成 C++ 头文件 |
| `B2B_BASIS` | 指定基场目录。默认优先使用项目中的 `field/maps/B2B_3mm`，其次使用 `/mnt/f/ANSYScleanWork/B2B_MM/fieldmaps/B2B_3mm` |
| `B2B_RUN_ID` | 为本次运行指定尚未使用的输出目录名。省略时由时间和进程号生成名称 |
| `B2B_TIMEOUT` | 单面雪崩程序的超时秒数，默认 `900` |
| `B2B_HV_A`、`B2B_HV_B` | 两面的正值放大电压，单位 V，默认 `650` 和 `700` |
| `B2B_ED_A`、`B2B_ED_B` | 两面的名义漂移场强，单位 V/cm，默认 `3500` 和 `1000` |
| `B2B_CONDA_ENV`、`GARFIELD_INSTALL` | 覆盖 Conda 环境与 Garfield++ 安装位置的自动选择 |
| `B2B_SKIP_CONDA` | 已手动配置运行环境时，可设为 `1` |

```bash
B2B_EVENTS=10 B2B_START_MODE=mesh bash scripts/run_validation.sh
B2B_ACTIVE_SIDES=A B2B_START_MODE=amp_entry B2B_EVENTS=10 B2B_OUTPUT_LEVEL=summary bash scripts/run_validation.sh
B2B_START_MODE=depth B2B_DRIFT_FRACTION=0.25 B2B_EVENTS=10 bash scripts/run_validation.sh
```

配置权威：几何来自与有限元网格绑定的 `geometry.txt`，材料由 `MPLIST.lis` 核对；`config/defaults.env` 集中定义其余运行默认值。切勿单独覆盖几何数字而不重新导出场图。

## 3 mm 几何和验证工作点

| 量 | A 面 | B 面 |
|---|---:|---:|
| 坐标侧 | +z | −z |
| 漂移间隙 | 3 mm | 3 mm |
| 放大间隙 | 0.1 mm | 0.1 mm |
| 阳极电势 | 0 V | 0 V |
| 丝网电势 | −650 V | −700 V |
| 名义漂移场强 | 3500 V/cm | 1000 V/cm |
| 阴极电势 | −1700 V | −1000 V |

PCB 厚 2 mm。丝网为同高度正交圆柱的布尔并，325 目，周期为 \(25.4/325=0.078153846\) mm，丝径为 0.023 mm。放大间隙从阳极量到丝网最近表面。ANSYS 坐标使用 mm，Garfield++ 使用 cm、ns、V、V/cm。

微观输运沿用项目的 Ar/CO₂/CF₄ = 45/15/40 配比，温压设为 293.15 K 和 760 Torr，关闭 Penning 转移。温压为验证设定。初始位置在一个丝网周期内均匀抽样，初始能量为 0.1 eV。注入位置和 Garfield++ 碰撞分别使用可复现的随机序列，种子随运行参数保留。

## 基底场与目录

ANSYS 导出文件位于 `F:\ANSYScleanWork\B2B_MM\fieldmaps\B2B_3mm`。项目通过 `field/maps/B2B_3mm` 符号链接读取该目录。合成要求 `ELIST.lis`、`NLIST.lis`、`MPLIST.lis`、`geometry.txt` 及四个 `PHI_*.lis`，启用 `--verify` 还需要 `DIRECT_CHECK.lis`。改动探测器几何后需重新导出整套文件。

| 路径 | 内容 |
|---|---|
| `field/B2B_MM_basis.mac` | 当前几何、四组基底场与直接解的 APDL 宏 |
| `field/compose_field.py` | 节点、单元和电极审计，电势合成及直接解校验 |
| `field/cases/AB_HV760_Ed3500/` | 已保存的双面 760 V、3500 V/cm 工作点 |
| `src/Simulation.hh` | 共用几何加载、单位换算、气体和场图设置 |
| `src/check_field.cc` | Garfield++ 场图采样与验收 |
| `src/single_electron.cc` | 固定位置注入单电子、雪崩与端点输出 |
| `src/TransportObservables.hh` | 轨迹 callback 分段、统计面首穿越、原始状态及近网损失分类、雪崩内时间 RMS |
| `src/gas_transport.cc`、`analysis/gas_transport.py` | 独立宏观均匀场 Magboltz 扫描、结果检查与 ROOT |
| `config/defaults.env`、`config/defaults.py` | 唯一运行默认配置、校验、自动生成 C++ 头和 shell 变量 |
| `src/heed_track.cc` | 同一入射径迹的 A/B 电离簇与微观漂移、雪崩 |
| `analysis/summarize.py` | CSV 交叉核对、收集和时间统计、ROOT 导出 |
| `analysis/plot_validation.py` | 用 PyROOT 绘制阳极收集数和条件首次到达时间分布 |
| `analysis/summarize_heed.py` | 核对 HEED 电离簇、电子、A/B 事件配对与时间，生成统计和配对 ROOT 树 |
| `scripts/run_validation.sh`、`scripts/run_heed_validation.sh` | 单电子和 HEED 两个运行入口 |
| `scripts/run_gas_transport.sh`、`scripts/run_scan.py` | 独立气体计算、工作点和注入深度扫描 |
| `tests/` | 单元测试、固定种子回归、物理筛查 |
| `scripts/run_common.sh`、`scripts/probe_environment.py` | 两个入口共用的环境探测、场图合成、编译与场图检查 |
| `results/<category>/<run_id>/` | 每批运行的电势快照、参数、CSV、ROOT 和日志 |
| `archive/` | 历史工作点、工程备份、旧构建目录和迁移脚本 |

单独生成一个工作点时，`--verify` 仍用 APDL 的 650/3500/700/1000 工作点核对四个基场。每面的叠加系数为放大电压 `HV` 和漂移压差 `Ed * drift_mm / 10`。`--audit` 检查网格、电极和电势覆盖。

```bash
python3 field/compose_field.py --basis field/maps/B2B_3mm \
  --output field/cases/manual_validation \
  --hv-a 650 --ed-a 3500 --hv-b 700 --ed-b 1000 --verify --audit
```

## 如何解释输出

统计在所有注入事件上计算阳极收集概率及 Wilson 95% 区间、Garfield++ 雪崩电子数 `ne` 的均值和平均收集电子数，零收集事件仍进入分母。首次到达时间只统计有阳极收集的事件，报告均值和样本标准差。

阳极收集要求终止状态为 `-5` 且终点距该面阳极小于 2 μm。Standard/Debug 的 `summary.json` 还用同一批轨迹重新统计 0.1、1、2 和 5 μm 容差（配置值也纳入）；Summary 不保存端点，无法独立重算的量为 `null`。当前几何使用理想接地阳极，这批结果描述该静电场内的单电子行为。

Phase 1 从网外包络向漂移区 5 μm 设置 pre-plane，从网内包络向阳极 5 μm 设置 post-plane。统计同一初始电子第一次沿阳极方向的穿越；pre/post 由本机 CPU Normal 连续步进 callback 的相邻空间点夹住，时刻线性插值，保留时间括区，不是库返回的解析交点，不能解析单步内未被采样的往返。放大区入口注入的漂移与透网统计不适用。`mesh_boundary_inferred` 是原生终止状态与当前圆柱网丝几何近邻推断，非显式材料 ID。提前电离、子代穿越独立计数。

ROOT `validation_A/B` 保留旧数值字段并新增输运、增益、时间分支；`Metadata`、`FieldValidation`、`AvalancheSummary` 以 JSON 对象保存机器可读报告。`effective_gain` 是单注入电子的收集数量，包含零；电荷字段是电子收集电荷**幅值** fC，不是感应电荷。各事件内部到达时刻的总体 RMS 与事件间首达样本标准差不同。

在启用 PyROOT 的环境中可绘制已有批次。将 `RUN_ID` 替换为实际目录名。

```bash
python analysis/plot_validation.py results/03_single_electron/RUN_ID results/03_single_electron/RUN_ID/distributions.png
```

## 独立气体输运及参数扫描

```bash
# 原装 Magboltz 可实际运行的低场对照（不生成微观碰撞表）
B2B_GAS_FIELDS=1000,3500 B2B_MAGBOLTZ_COLLISIONS=1 bash scripts/run_gas_transport.sh

# 固定 Ed，A-only HV；B 的实际边界明确置零
python3 scripts/run_scan.py --axis hv --values 650 660 --active-sides A --events 2 --start-mode amp_entry --output-level summary
# 固定 HV，B-only Ed；以及对称工作点两种漂移深度
python3 scripts/run_scan.py --axis ed --values 1000 1500 --active-sides B --events 2 --start-mode mesh
python3 scripts/run_scan.py --axis depth --values 0.25 0.75 --active-sides AB --hv-a 650 --hv-b 650 --ed-a 3500 --ed-b 3500 --events 8
```

不提供 `B2B_GAS_FIELDS` 时从已验证工作点场图的名义场和体区实际采样生成扫描计划（采样最大值不等同全空间极值）。输出 `csv/gas_transport.csv` 与 `root/gas_transport.root`，单位为 cm/ns、√cm、cm⁻¹；有效 Townsend 是返回的 α−η，误差为原生相对百分数，缺失不能当零。本机原装 Magboltz 11.19 的 SST 高场输出存在 Fortran FORMAT 错误；详见 [验证和独立修正副本](docs/VALIDATION.md)，不要覆盖现有安装。`run_scan.py` 每个工作点用独立 run ID，生成 `results/06_parameter_scans/<scan_id>/scan_manifest.json`、`scan_summary.csv` 和 `root/scan_summary.root`。

本次独立 FORMAT 修正库已通过原装库的低场精确对照。高场五点实测命令（仅为该 gas 进程加载项目局部库）：

```bash
B2B_MAGBOLTZ_LOCAL_LIB="$PWD/results/02_gas_transport/phase1_local_magboltz_1796350244/libMagboltz.so.11" \
  B2B_GAS_FIELDS=1000,3500,65000,70000,87500 B2B_MAGBOLTZ_COLLISIONS=1 \
  bash scripts/run_gas_transport.sh
```

## 用 HEED 模拟原初电离

```bash
# 快速查看电离簇的深度和电子多重性
B2B_HEED_MODE=ionization B2B_EVENTS=64 bash scripts/run_heed_validation.sh

# 电离簇 → 电子漂移 → 雪崩和阳极收集
B2B_HEED_MODE=avalanche B2B_EVENTS=2 bash scripts/run_heed_validation.sh
```

默认验证轨迹为动量 1 GeV/c 的 μ⁻，从 A 面沿 −z 正入射。用 `B2B_PARTICLE`、`B2B_MOMENTUM_EV`（单位 eV/c）和 `B2B_HEED_SEED` 可改变粒子、动量和种子。默认运行 4 条径迹。每条轨迹的 A/B 共用事件编号和横向入射坐标。程序在两个漂移气体区分别生成电离簇，并让 B 段的入射时刻包含从 A 段入口飞来的时间。PCB 和丝网只计几何飞行距离，模型把原初电离限制在两个漂移区。

`heed_clusters.csv` 保存电离簇位置、时间、转移能量和电子数。`heed_electrons.csv` 保存各个 HEED 电子的实际出发点和时间，完整模式还记录该电子引发的收集结果。`heed_events.csv` 每个事件有 A/B 两行，保留零簇和零收集事件。`heed_summary.json` 是统计结果，`root/heed.root` 中的 `heed_paired` 树每条入射径迹占一行。

完整模式沿用同一 ANSYS 电场和阳极判据。阳极首次到达时间描述载流子输运。与 PSI 读出定时比较还需要实际入射粒子与动量、权重场、感应电流和 APV25 波形处理。

## 接口参考

- [Garfield++ 用户指南](https://garfieldpp.web.cern.ch/doxygen/UserGuide.pdf)
- [Garfield++ CMake 与 API 手册](https://garfieldpp.web.cern.ch/doxygen/Garfield_Manual.pdf)

## Phase 2：独立 HEED 与 μ 子本征响应

新入口不替换既有 `run_heed_validation.sh`，而将初级电离和雪崩解耦为可复验的两步。请先读 [Phase 2 报告](docs/PHASE2_REPORT.md)、[源码阅读指南](docs/source_reading_guide.md) 与 [几何和网格审查](docs/phase2_geometry_validation.md)。

```bash
export B2B_CONDA_ENV=hep_env GARFIELD_INSTALL=/home/thoriatong/garfieldpp/install
# 1. 独立 HEED：同一 μ 子事件的 A/B 气体板层；无需场电势、不做电子雪崩
B2B_EVENTS=10000 B2B_PRIMARY_SIDES=AB B2B_THETA_DEG=0 B2B_HEED_SEED=20261202 \
  bash scripts/run_primary_heed.sh
# 单面、2 mm、30° 入射（仅气体研究，不代表 2 mm FEM）
B2B_EVENTS=10000 B2B_PRIMARY_SIDES=A B2B_PRIMARY_GAP_A_MM=2 B2B_THETA_DEG=30 \
  bash scripts/run_primary_heed.sh
# 2. 参考场，统一的单电子雪崩及 2/5/10/20 μm 同事件观察
B2B_HV_A=760 B2B_HV_B=760 B2B_ED_A=3500 B2B_ED_B=3500 \
  B2B_PHASE2_DIAGNOSTICS=1 B2B_EVENTS=16 B2B_OUTPUT_LEVEL=summary B2B_TIMEOUT=3600 \
  bash scripts/run_validation.sh
# 3. 完整 μ 子事件响应：先用已经完成的独立 HEED 与 gas 批次
B2B_PRIMARY_RUN=results/04_primary_ionisation/phase2_primary_ab3_1796377612 \
  B2B_GAS_RUN=results/02_gas_transport/phase2_gas_1796377170 B2B_ACTIVE_SIDES=AB \
  B2B_MUON_START_EVENT=8857 B2B_EVENTS=1 B2B_MUON_SEED=20261202 B2B_TIMEOUT=3600 \
  bash scripts/run_muon_response.sh
```

`B2B_PRIMARY_X_CM/Y_CM` 同时设置固定入射点，默认在 A 入口单胞均匀抽样；`B2B_THETA_DEG/B2B_PHI_DEG` 指相对 −z 的角度。`B2B_MOMENTUM_EV` 单位 eV/c。μ 子运行默认参考 HV=760 V、Ed=3500 V/cm；`B2B_ACTIVE_SIDES=A/B/AB` 实际改变电极电压，off 侧默认 HV/Ed=0。使用相同源、起始 event ID、事件数与种子运行三次，再用 `analysis/phase2_compare_muon.py --a-only ... --b-only ... --ab ... --output <new_directory>` 比较五种本征观测范围。8857 是成本受控的低初级电子数测试事件，不是无偏物理样本。运行前请评估雪崩计算成本；大增益下每条 μ 子可耗费数十分钟。保留所有原始 CSV 和 ROOT，不覆盖旧 run。

Phase 2 研究中的“时间”是微观电子输运与收集时刻；没有权重场、动态 Ge、真实感应信号或 APV25，不是实测电子学时间分辨率。


## 结果目录导航

结果现按物理用途自动保存于 01–07 分类。详见 [结果导航](results/README.md)、[目录组织与旧路径兼容](docs/result_layout.md)。

## PSI π− 与 Phase 0–2 续验收（2026-12-05）

用户确认 PSI 参考条件为 π− 350 MeV/c、正入射、3 mm/760 V/3500 V cm⁻¹。入口仍复用 `primary_heed` → 冻结源 → `muon_response` 连续微观载流子输运（历史程序名保持兼容）。新增 `B2B_PRIMARY_PARTICLE=pi-`（可选 `pi+`、`mu-`、`mu+`，原 `muon` 默认保留），`B2B_PARTICLE_ENDPOINTS=1` 可保存全部原生端点，批次续算支持固定源和真实 A/B/AB 工作场。报告：[物理验收、图表、成本及运行命令](docs/PHASE02_PSI_VALIDATION_20261205.md)。先看 [统一图表目录](results/07_verification/phase02_physics_20261205/figures_delivery/) 再按需打开各原始 run。未完成事例不是零响应；不以微观载流子时间代替真实读出时间。

## 2026-12-08 生产计划与事例级结果（200 条共同事例）

见 [生产管理、统计报告和可复制的 WSL 补算/继续生产命令](docs/PHASE02_CAMPAIGN_20261208.md)。实际 600 个 manifest 接受任务加独立 event 0，200 条共同事例；缺 event 11、151、180 的六个工况。`scripts/campaign_status.py` 查询进度和实际 ROOT 验收；`scripts/run_particle_batches.py --resume` 无 `--execute` 仅预览，精确 `--task EVENT:CASE`，单次 `--attempt-timeout`，`--through-event` 限制源 ID。生产仅用户手动执行。实际共同事例结果与 11 张图：[psi_pi_minus_common200_20261208](results/05_muon_response/psi_pi_minus_common200_20261208/)；统计明确保留缺失选择偏差，未假造 203 条结果。

## 粒子事例生产：终端进度显示

生产调度器支持 `--progress auto|bar|plain`：
- `auto`（默认）：标准错误连接交互终端时使用 hep_env 中已有的 tqdm；否则输出普通文本。
- `bar`：强制使用原位置刷新的进度条；若 tqdm 不可导入则回退至普通文本。
- `plain`：无控制字符的普通文本，每约 15 秒输出一次汇总（以及开始、结束和重要异常）。
- 加 `--progress-detail` 显示每个活动任务的事例编号/范围、供电模式、运行阶段、已运行时间、输运超时上限和已写入的活动面初级电子记录数。交互显示约每 2 秒刷新，不查询大体积电子端点文件。

进度条分子为本次已经终结的尝试（成功、失败或中断），分母为本次选中的任务。只有通过原 ROOT/CSV/JSON 验收并写入 manifest 的任务才计入累计已验收数；未启动的任务为 skip。三供电模式共同完成事例数以 A-only、B-only、AB 已验收事例 ID 集合的交集计算，目标为 manifest 规划事例数；指定较小的 `--through-event` 时另显示所限事例范围的共同完成数和目标数。独立保存在计划之外的先导事例（如 event 0）不计入此实时统计。ETA 基于当前已终结尝试/经过壁钟时间的平均速率，仅为估计，不能保证长尾雪崩、重试或实际生产耗时。

详细模式中的 `seeds x/y` 是当前任务活动供电面已完整写入的初级电子源记录数 / 冻结 HEED 源记录数，包含该面未进入实际输运的电子；它不是收集效率。单次雪崩尚未完成时该数不会增加，运行时钟仍刷新。C++ 物理源码及输运回调不变；各阶段和雪崩完整日志仍保存在原日志目录。

```bash
cd ~/workplace/B2BMM_Simulation
unset LD_LIBRARY_PATH PYTHONPATH ROOTSYS CMAKE_PREFIX_PATH
export B2B_CONDA_ENV=hep_env GARFIELD_INSTALL="$HOME/garfieldpp/install"
py="$HOME/miniforge3/envs/hep_env/bin/python"
manifest=results/05_muon_response/campaigns/psi_pi_minus_2000_20261205/campaign.json

# 预览待执行任务（不启动生产）
"$py" scripts/run_particle_batches.py --manifest "$manifest" --resume --max-new 12

# 生产由用户手动启动：交互终端，详细进度
"$py" scripts/run_particle_batches.py --manifest "$manifest" --resume \
  --execute --workers 6 --max-new 12 --progress auto --progress-detail

# 需要补算时，继续使用原 --task 和 --attempt-timeout；非交互日志用 plain。
# 例如指定已存在且未验收的 event/case，不会重复计算已验收任务。
```

