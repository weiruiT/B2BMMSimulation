# Phase 0 / Phase 1 重构交付报告

2026-12-04 · 项目 `/home/thoriatong/workplace/B2BMM_Simulation`

## 1. 原始架构与审查结论

原流程为 ANSYS 基场 → Python 电势合成 → Garfield++ 场图检查 → 单电子/HEED → CSV、ROOT。主要问题是工作点、气体和收集判据分散，mm/cm 与 A/B 全局坐标容易混淆，旧单电子输出只有事件/端点及阳极统计，缺少宏观气体、初级透网、连续时间观测和扫描入口。原有 APDL 几何、材料和场图为理想等效 Ge 阳极、同层正交圆柱网丝，原始导出仍是权威数据。详细原始调用链及决策见 [architecture.md](architecture.md)。

项目根目录起始不存在 `.git`。修改前将活动源码完整备份到 `archive/refactor_phase0_before_20261203_1796289731/`，运行两组基准，保留已有数据和失败的开发批次。没有 Git 提交或推送。

## 2. 修改后的架构

| 物理职责 | 当前入口和核心实现 |
|---|---|
| Layer 1 Field | `field/B2B_MM_basis.mac`、`compose_field.py`、`src/Simulation.hh`、`check_field.cc` |
| Layer 2 Gas transport | `scripts/run_gas_transport.sh`、`src/gas_transport.cc`、`analysis/gas_transport.py` |
| Layer 3 Primary ionization | 原有 `run_heed_validation.sh`、`heed_track.cc`、`summarize_heed.py`，本轮仅兼容性维护 |
| Layer 4 Microscopic transport | `run_validation.sh`、`single_electron.cc`、`TransportObservables.hh`、`summarize.py`、`run_scan.py` |
| Layer 5 Weighting/signal | Phase 2+ 规划 |
| Layer 6 Electronics/timing | Phase 2+ 规划 |

`config/defaults.env` 与 `defaults.py` 管理统一运行默认值和配置快照。CMake 从快照生成 C++ `Defaults.hh`。几何由原场图 `geometry.txt` 提供并经过节点/材料审计。所有运行写入独立 `results/<category>/<run_id>/`，保留参数、软件环境、随机种子、源/场图/可执行文件哈希、结果及日志。物理模型见 [physics_design.md](physics_design.md)，单位见 [coordinates_and_units.md](coordinates_and_units.md)。

## 3. 文件清单

| 类别 | 文件 |
|---|---|
| 修改 C++/构建 | `CMakeLists.txt`、`src/Simulation.hh`、`src/check_field.cc`、`src/single_electron.cc`、`src/heed_track.cc` |
| 新增 C++ | `src/gas_transport.cc`、`src/TransportObservables.hh` |
| 修改 Python/shell | `field/compose_field.py`、`scripts/run_common.sh`、`scripts/run_validation.sh`、`scripts/run_heed_validation.sh`、`analysis/summarize.py` |
| 新增配置/运行/分析 | `config/defaults.env`、`config/defaults.py`、`scripts/run_gas_transport.sh`、`scripts/run_scan.py`、`scripts/build_magboltz_format_fix.py`、`analysis/gas_transport.py` |
| 新增验证 | `tests/regression.py`、`tests/physics_validation.py`、`tests/test_transport.cc`、`tests/test_field_validation.py`、`tests/test_configuration_and_scan.py`、`tests/test_gas_transport.py`、`tests/test_summarize.py` |
| 修改或新增文档 | `README.md`、`AGENTS.md`、`docs/architecture.md`、`docs/physics_design.md`、`docs/coordinates_and_units.md`、`docs/data_schema.md`、`docs/VALIDATION.md`、本报告 |

与备份进行 SHA-256 比较确认 `field/B2B_MM_basis.mac`、`analysis/summarize_heed.py`、`analysis/plot_validation.py`、`scripts/probe_environment.py`、`.gitignore` 文件内容一致。

## 4. 核心函数与物理量

- `compose()` 逐节点线性叠加四个单位势基底；审计实际电极电势并与固定直接解比较。
- `Geometry` 显式 mm→cm；`setupGas`、`setupField` 分离宏观配置和 FEM 导入；`isAnodeHit` 沿用 status=-5 且距离阳极小于配置容差。
- `checkPotentialClosure` 比较 \(\Delta V+\int E_z dz\)，`sampleRegion` 检查代表区间的场强方向和均值，对称/关闭侧按实际工作点筛查。
- `runMagboltz` 计算匀强场的速度、纵横扩散、电离和附着，α_eff=α−η。微观输运仍使用原 ANSYS 场与碰撞表。
- `injectionPlan` 给出清晰的初始位置和统计面，`recordStep`/`reconstructStepPaths` 捕获并检查本机 CPU Normal 连续轨迹，`firstForwardCrossing` 求首次夹区插值，`recordIonisation` 求全部谱系的最早放大区电离。
- `primaryLossType` 结合终止状态与几何给出初始电子损失分类，`ArrivalMoments` 计算单事件收集端点的总体时间 RMS。
- `summarize` 使用初始电子为透网分母、所有注入为有效增益/收集效率分母，计算 Wilson95、均值、样本标准差及标准误，保存全事件零值和条件时间。`run_scan.py` 逐点验证工作电场并汇总。

## 5. 实际验收状态

| 任务 | 状态 | 实际证据 / 范围 |
|---|---|---|
| P0.1 审查、基准、回归 | VERIFIED | 原始 8/面单电子 + 1 HEED；新旧 PRNSOL/CSV/ROOT 全精确比对 |
| P0.2 单位 | VERIFIED | 本机 API 源码、cm/ns/eV 等运行数据、fC 电子电荷幅值及信号接口单位核实 |
| P0.3 配置 | VERIFIED | 配置快照与自动 C++ 生成、旧/新配置分析兼容，实际合法/非法配置测试 |
| P0.4 场图验证 | VERIFIED | 材料、边界、直接解、方向、闭合、区域平均、镜像、对称工作点及关闭侧样本 |
| P0.4 FEM 精度收敛 | BLOCKED | 缺少第二套实际同几何细化网格 |
| P1.1 气体输运 | VERIFIED（低场原装、五点局部修正库） | 2 点原装与 5 点局部库 ROOT；原装高场 BLOCKED，见下文 |
| P1.2 连续电子输运 | VERIFIED | 步进 callback 及端点归属，原 16 事件/16034 端点数值不变 |
| P1.3 Mesh transmission | PARTIAL | 初始电子夹区首穿越、效率分解、子代诊断和统计已验证；真实撞网材料 ID 与单步内解析交点在本机 API 中不可直接获得 |
| P1.4 单电子雪崩、增益统计 | VERIFIED | 漂移深度、Mesh 上游、放大区入口三类注入，所有零收集纳入分母 |
| P1.5 时间观测 | VERIFIED（所定义观测量） | Debug 路径复算夹区时刻，独立端点复算首/平均/末次、RMS；单步内未采样往返仍受限 |
| P1.6 参数扫描 | VERIFIED | A-only HV、B-only Ed、对称 AB 深度各两点；6 个独立工作点完成 |
| ROOT 输出与旧数据兼容 | VERIFIED | GasTransport、validation_A/B、Metadata/FieldValidation/AvalancheSummary、ScanSummary 实际写入及回读；旧树字段数值复核 |
| 既有 HEED 配对兼容性 | VERIFIED | 最终 1 条径迹，21 簇、29 电子及全部旧 ROOT 字段精确匹配 |
| 新 Layer 3/5/6 | DEFERRED | 参见后续开发建议 |

## 6. 构建、运行和具体结果

现有 Conda `hep_env`、Python 3.12.13、ROOT/PyROOT 6.38.04、CMake 3.28.3、C++ GNU 14.3.0、Garfield++ `/home/thoriatong/garfieldpp/install`。完整命令示例、实际 run ID、场图和气体数值、基准日志链接整理于 [VALIDATION.md](VALIDATION.md)。全项目成功编译，CTest 1 个通过，最终 Python unittest 17 个通过，回归工具自测 2 个通过。`check_field.cc` 的聚合结构初始化存在 2 条缺少显式初始化成员的编译警告，成员按默认初始化，真实场图验收均完成。

核心连续输运回归 `results/07_verification/phase1/phase1_regression_1796350168/regression.log` 使用 atol=rtol=0，A/B 各 8 事件，端点分别 4581/11453。最终 HEED 回归 `results/07_verification/phase1/phase1_final_heed_1796353070/regression.log` 同样精确。重新分析历史 Phase 0 和 Phase 1 数据并核对 ROOT 在 `results/07_verification/phase1/phase1_reanalysis_1796353807/`，修复了旧配置未包含 Phase 1 新键时的历史读取问题。

默认不对称工作点输运实际结果：A/B pre 到达均为 8/8，post 到达 7/8 与 6/8，Wilson95 区间分别约 [0.529,0.978]、[0.409,0.929]；平均有效增益为 547.50±168.21、1387.75±548.34（SEM）。原装 Magboltz 名义场速度预测 pre 首达时间 14.6328/38.1108 ns，实际 14.5804/37.5506 ns，差 −0.36%/−1.47%。对称深度两个小样本的六项置换检验 p 均 ≥0.05。本样本仅支持已记录的筛查结论，样本量限制对称性检验能力。完整输入和统计报告 `results/07_verification/phase1/phase1_physics_validation_20261204.json`。

## 7. ROOT 数据布局与运行示例

详细分支、统计定义及缺失值见 [data_schema.md](data_schema.md)。历史 ROOT 保持原始格式。新事件树保留原分支名称和值，计数/ID 为 Long64_t，物理量 Double_t，文本字段 std::string。依赖旧 Double_t 分支类型的读取程序应调整新树分支类型绑定。Standard、Debug 还保留原生电子端点 CSV，Debug 额外持久化初始电子的步进记录。

```bash
# 在实际项目 WSL 目录运行
export B2B_CONDA_ENV=hep_env GARFIELD_INSTALL=/home/thoriatong/garfieldpp/install
B2B_EVENTS=8 bash scripts/run_validation.sh
B2B_START_MODE=depth B2B_DRIFT_FRACTION=0.25 B2B_EVENTS=8 bash scripts/run_validation.sh
python3 scripts/run_scan.py --axis hv --values 650 660 --active-sides A --events 2 --start-mode amp_entry --output-level summary
B2B_GAS_FIELDS=1000,3500 B2B_MAGBOLTZ_COLLISIONS=1 bash scripts/run_gas_transport.sh
```

通过 `B2B_MAGBOLTZ_LOCAL_LIB` 显式选择已验证的项目局部修正库可复现高场五点，命令和编译证据见 [VALIDATION.md](VALIDATION.md)。默认库选择仍由原安装决定。

## 8. 已采用近似、决策与后续工作

- Mesh 统计面离内、外包络各 5 µm 是新的数值观察约定。虚拟面穿越通过相邻 pre-step 点夹区，时刻线性插值，无法解析单步内往返。实际撞丝网标签由 -5 与当前圆柱网丝表面近邻推断。单电子轨迹观测没有重置能量或方向。
- 开启原生细分漂移线在本机改变内部方向归一化计数，开发阶段出现固定种子不一致，也保留了失败证据。改用 callback 后完成严格回归。库升级需重新验证这个假设与轨迹归属顺序。
- 原装 Magboltz 11.19 SST 输出缺少一个 Fortran FORMAT 逗号，高场程序异常退出。项目内另编译只插入该逗号的局部库，并在加载前校验解析路径。初次 LD_LIBRARY_PATH 尝试被 RPATH 拒绝，后改为仅本气体进程的 LD_PRELOAD。低场两个点及全部误差逐字段一致，高场三点完成。原装源码和安装库最终 SHA-256 与修改前一致。
- 保留理想等效 Ge 接地面、平面周期、原 ANSYS 网格、气体配比与温压。实际对称电场的总网格收敛、真实编织丝网、放大间隙实测和大样本探测器性能仍需后续验证。
- Phase 2 推荐先用真实几何与两套有限元网格核查场图，再验证 HEED 入射与电离层次。此后结合真实 Pad 连接、Ge 有限方阻、权重场与感应信号，最终引入 APV25 波形、噪声、采样与同实验口径的定时。
