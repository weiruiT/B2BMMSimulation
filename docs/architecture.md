# 项目架构与 Phase 0 审查

本文件基于当前 `/home/thoriatong/workplace/B2BMM_Simulation` 的真实源码。原目录不是 Git 仓库，Phase 0 开始时没有 `.git` 或 `AGENTS.md`。已有源文件与 2026-12-03 保存的两份 `layout_*` 批次中的源码哈希一致，历史结果予以保留。

## 原始调用链

| 部分 | 入口/主要函数 | 输入、输出与职责 |
|---|---|---|
| ANSYS 几何/静电 FEM | `field/B2B_MM_basis.mac` | 五个几何体、SOLID123 网格、材料和电极节点、4 组单位基场及 1 个直接解；独立于 Garfield++ 运行 |
| 基场合成与审计 | `field/compose_field.py`: `Geometry.read`, `read_potential`, `read_elements`, `compose`, `residual`, `main` | 基场目录 → 当前 `PRNSOL.lis`、`config.json`、`fieldmap_validation.json` |
| 环境/构建 | `scripts/probe_environment.py`, `scripts/run_common.sh`, `CMakeLists.txt` | 探测已安装 ROOT/Python/Garfield++，管理独立运行目录，不安装新软件 |
| 场图加载 | `src/Simulation.hh`: `Geometry`, `setup`, `isAnodeHit` | 导入 FEM 单位、设置气体、镜像周期、几何和阳极判据 |
| 场图筛查 | `src/check_field.cc`: `sample`, `checkPotentialClosure`, `main` | 四代表点、镜像和体区路径积分闭合，输出 `field_probes.csv` |
| 单电子 | `scripts/run_validation.sh` → `src/single_electron.cc` → `analysis/summarize.py` | A/B 各自注入一个电子；连续 `AvalancheElectron`，保存事件、端点，统计和 ROOT |
| 已有 HEED | `scripts/run_heed_validation.sh` → `src/heed_track.cc` → `analysis/summarize_heed.py` | 同入射粒子 A/B 漂移区两段电离簇与热化电子；可选雪崩；事件/簇/电子表及配对 ROOT |
| 绘图 | `analysis/plot_validation.py` | 离线读取单电子 CSV，绘制正收集和条件首达分布 |

两条主运行路线共享环境探测 → 电势合成 (`--audit --verify`) → CMake → `check_field` → 各自输运 → 分析/ROOT。原始 ANSYS 数据在 Windows F 盘或 WSL `/mnt/f/ANSYScleanWork/B2B_MM/fieldmaps/B2B_3mm`；项目 `field/maps/B2B_3mm` 是链接。`field/cases/` 是保存的工作点，不是控制整个仿真的总配置。`archive/` 是历史布局，不是主入口。

## 原始问题与渐进式重构决策

- 物理默认值分布于 APDL、Python、shell、C++。独立 `compose_field.py` 曾与主入口 B 面默认值不一致；将运行默认值集中在数据文件，保持直接解参考电压固定，不能把参考改成当前扫描点。
- 原始 C++ `Geometry` 成员及变量没有单位后缀，且 x/y/z 与 A/B 局部距离容易混淆；采用明确的 `_cm`、`_ns`、`_eV` 等命名，单一边界处换算 ANSYS 长度。
- 场图筛查原有路径闭合和漂移区中点检查；它不是网格收敛，放大区电场非均匀，不能强制每一点等于名义 `HV/gap`。扩充物理检查但不改动基场或边界。
- 原有单电子端点/收集回归必须保留；`ne` 不是收集数。将新增诊断与文件输出、统计分离，不引入无用类，不人为拆断电子输运。
- 原有 HEED 只在两个漂移气体区生成两段电离轨迹，PCB/网丝仅用几何飞行时间关联；保留并审查，不开发新初级电离、权重场或电子学模块。

## Phase 0 结构

新增 `config/defaults.env`（数据配置）与 `config/defaults.py`（严格解析、生成 C++ 头），CMake 从同一配置快照生成 `Defaults.hh`；几何仍由原始 `geometry.txt` 导入并与网格审计，材料期望值与导出核对，不将几何参数另行改写。运行元数据保留参数、随机种子、输入/源码/可执行程序哈希。这个决策不要求迁移已有目录。

```
field/    ANSYS 基场、节点势合成与审计
config/   数据默认值和显式配置边界
src/      共享几何/气体/场图、场图验收、输运入口
scripts/  环境、构建、运行流程
analysis/ 结果检查、物理统计、ROOT 输出与绘图
tests/    独立验证与固定种子前后回归
docs/     物理设计、坐标单位、数据与验收说明
results/  只新增 run ID，保留全部已有数据
```

`tests/regression.py` 从两个完成的 run 读取旧字段并逐项对比，允许新增字段、树；它不比较 ROOT 文件字节，而是逐项对照 CSV 和 ROOT 数值内容。测试结果见 `docs/VALIDATION.md`；仅代码存在不代表已验证。

## Phase 1 设计边界

新增独立 Magboltz 宏观输运扫描和在连续微观雪崩上的观察统计。通过明确的虚拟 Mesh 统计面及本机 API 可证实的初始电子身份/轨迹记录筛查透网；不把所有子代电子端点当成初始电子穿越。增益、事件收集概率、事件间首达涨落和单雪崩时间展宽分开。关闭一面工作电场时要明确实际电极边界，不仅跳过模拟该面。实际交付与限制见验收文档，尚未验证的部分不能成为实验结论。

### Phase 1 实际调用关系

| 入口 | 模块 | 输出 |
|---|---|---|
| `scripts/run_validation.sh` | `run_common.sh` → `compose_field.py` → `check_field` → `single_electron` → `summarize.py` | 运行配置、场图、单电子统计与 ROOT |
| `single_electron.cc` | `injectionPlan` → `setupGas` / `setupField` → 单次 `AvalancheElectron` → `recordStep` / `recordIonisation` → `reconstructStepPaths` / `firstForwardCrossing` / `primaryLossType` | 连续轨迹观察 |
| `scripts/run_gas_transport.sh` | `gas_transport.py plan` → `gas_transport.cc:runMagboltz` → `gas_transport.py archive` | 匀强场宏观输运系数、单位与统计误差、动态库来源、ROOT |
| `scripts/run_scan.py` | 固定配置与种子 → `build_point` → 单点运行入口 → 校验实际电势 → 汇总/ROOT 回读 | 单点独立运行，`ScanSummary` 一行/工作点/面 |
| `tests/` | CTest 轨迹算法、独立 Python 测试、`regression.py`、`physics_validation.py` | 软件回归与物理一致性筛查 |

本机库在 `EnableDriftLines(true); SetCollisionSteps(1)` 时保存路径会重置参与方向归一化的 `nColl`，实际曾造成固定种子端点变化（保留 `results/07_verification/phase1/phase1_dev_20261203_1796290619` 作为开发对照）。实际方案关闭原生细分路径存储，采集 pre-step callback，使用本机 CPU Normal 逐个 seed 的提交顺序和完整初态（位置、时间、能量、方向）、端点及时间序列检查观测。API 未提供显式父子 ID 或解析穿越回调。归属不明的轨迹令该运行失败。仅 Debug 持久化初始电子路径。固定随机数及场图时，新方案旧字段和端点与基准精确相同，见验收。

## Phase 2 调用关系增量

```text
run_primary_heed.sh
  -> primary_heed -> PrimaryIonisation.hh: DriftSlab / TrackHeed
  -> phase2_primary.py -> primary.root (冻结 event/side/cluster/electron)
run_validation.sh
  -> compose / check_field -> single_electron
  -> ElectronTransport::simulate -> measurePlanes / ionisationRegion
  -> summarize.py + phase2_single.py（可选）
run_muon_response.sh
  -> compose / check_field -> phase2_muon.py prepare（来源、气体、几何、Ed）
  -> muon_response -> 每个冻结初级电子 ElectronTransport::simulate
  -> phase2_muon.py analyze -> 聚合单侧/联合事件 ROOT
  -> phase2_compare_muon.py -> 五种实际工作及分析范围共同样本
```

`ElectronTransport.hh` 是新 muon 和原单电子共享的连续输运实现，不创建另一套雪崩物理。Phase 2B 的 gas-only 板层研究与工作电场无依赖；以其冻结 CSV 为 2C 输入，来源 SHA-256 写入响应 metadata。Phase 1 原始 `heed_track` 入口保留，与新模块共享 DriftSlab。分析函数与 C++ 物理过程分离；Python 输出写 ROOT、回读并作图。详见 [源码阅读指南](source_reading_guide.md)。
