# 电场与单电子雪崩验收

每次运行的数据和日志集中在 `results/<category>/<run_id>/`，用 `run_status.json` 判定该批次是否完成。单电子和 HEED 入口共用场图合成与检查流程，随后分别验证各自的事件输出。

## 1. ANSYS 电势合成

- `field/compose_field.py` 检查 `geometry.txt`、NLIST、ELIST 与四组基场的一致性，核对节点、十节点 SOLID123 单元、材料与电极覆盖。
- 按 APDL 的 A 面 650 V、3500 V/cm 和 B 面 700 V、1000 V/cm 重建基准工作点，再逐节点与 `DIRECT_CHECK.lis` 比较。合成结果回读后再次核对。
- 在 `case/fieldmap_validation.json` 查看节点和单元总数、边界与材料统计、误差和输入 SHA-256。已核对的 3 mm 导出包含 328,160 个节点及 223,906 个单元。该工作点的逐节点最大绝对差约为 \(5.23\times10^{-12}\) V，RMS 差约为 \(6.59\times10^{-13}\) V。

## 2. Garfield++ 场图验收

- 检查 A、B 两面漂移区与放大区的代表点。四点须位于配置的气体中、场状态为 `0`、场强和电势有限，且轴向电场方向与几何一致。漂移区中点的场强与名义值相差须在 5% 内。
- 分别对 x 与 y 镜像采样，核对相应场分量的符号及其余分量和电势。场探针坐标、向量、电势、状态和气体标志在 `csv/field_probes.csv` 中。
- 在两面、两个气体区分别沿 z 检查 \(\Delta V+\int E_z\,dz\)。从区段的四分之一到四分之三处，以 17、33、65 个点作梯形积分。65 点的闭合残差绝对值最多为 \(0.05\,\mathrm V+0.01\lvert\Delta V\rvert\)，33 到 65 点的积分变化最多为 \(0.01\,\mathrm V+0.002\lvert\Delta V\rvert\)。四条路径的结果在 `logs/pipeline.log` 中。

这些检查评估导入、场方向、镜像与区域内插值。评估网丝附近的空间离散误差仍需不同有限元网格在相同坐标的比较。真实编织网丝与当前同高度正交圆柱几何的差异需独立估计。

## 3. 微观输运与输出完整性

- 检查 A、B CSV 的事件编号和事件数。用电子端点另算每个事件的端点数、收集数及首次、平均、末次到达时间，与事件表逐项交叉核对。零收集事件的到达时间保留为 `nan`。
- 阳极判据要求 `status=-5` 与到阳极距离小于 2 μm 同时成立。`summary.json` 的 `anode_tolerance_sensitivity` 报告 0.1、1、2、5 μm 各阈值下的收集事件数、收集概率、平均收集电子数及条件到达时间。留存的端点状态可区分离开漂移介质与气体附着等过程。
- 复核 `root/validation.root` 中的 A、B TTree 及其行数。`environment.json` 记录探测的运行环境，`run_parameters.json` 保存实际运行参数、随机种子及源码哈希。使用 `summary.json` 和 `logs/pipeline.log` 查阅成功批次的统计值和执行记录。

条件首次到达时间宽度只对应选定气体、工作点和注入深度下有收集的单电子事件。A/B 是独立单电子样本，双面时间重建需要共同的入射粒子参考和读出模型。

## 4. HEED 双面初级电离批次

`scripts/run_heed_validation.sh` 在场图验收后执行 `heed_track`。每条正入射轨迹先进入 A 面漂移区，再到达 B 面漂移区，两段共用横向坐标与事件编号。A 段起始时间取零，B 段以两段入口间距除以 `beta*c` 得到飞行时间。HEED 分别在两个有限气体区输运 δ 电子并记录各个热化电子的位置和时间。当前模型将初级电离限制在漂移区，跨越 PCB 和丝网时保持直线和固定速度。

在 `avalanche` 模式下，位于对应漂移区和有效 ANSYS 气体中的 HEED 电子从各自的位置和时间开始微观雪崩，热化电子初始动能设为 0.1 eV。输出的 `transported` 标志保留接收或跳过状态。带电粒子入射、电离簇、漂移种子和阳极收集保存在各自层级，分析步骤核对计数、时间先后、A/B 配对以及每事件的首次到达时间。ROOT 的 `heed_paired` 树每条入射径迹一行。

`ionization` 模式可用来检查沿深度分布及簇大小。使用固定种子可以逐条比较两种模式的 HEED 电离记录。阳极首次到达时间是输运观测量，读出定时还需要权重场和电子学模型。

## 5. Phase 0 修改前基准与关键回归

2026-12-03 开始重构前，在当前项目运行并完成以下批次（不可覆盖）：

- `results/07_verification/phase0/phase0_before_20261203_1796289731_single`：每面 8 次中点注入；两个事件表各 8 行，A/B 分别 4581/11453 个电子端点。
- `results/07_verification/phase0/phase0_before_20261203_1796289731_heed`：1 个 HEED avalanche 配对事件，2 段、21 个簇、29 个热化电子；保留已有 Layer 3 实现作回归，不代表对真实完整 PCB 粒子输运的验收。

同一软件环境、场图、物理工作点、注入设置与种子下完成前后运行，用下列命令校验（把 POST_* 替换为实际后续 run ID）：

```bash
python tests/regression.py --self-test
python tests/regression.py \
  --single-before results/07_verification/phase0/phase0_before_20261203_1796289731_single \
  --single-after results/03_single_electron/POST_SINGLE \
  --heed-before results/07_verification/phase0/phase0_before_20261203_1796289731_heed \
  --heed-after results/05_muon_response/POST_HEED
```

测试逐项比较：

1. `completed` 状态、数组几何、实际工作点、输入/输出电势哈希、验收 JSON、配置和运行环境；重构后源码/可执行程序哈希预期变化，不要求相等。
2. 旧 CSV 全部 legacy 字段及行顺序，包含每个事件全部端点、探针和全部 HEED 事件/簇/电子；新增列允许存在，丢失旧列或改变值失败。默认解析后的数值精确比较（`atol=rtol=0`，NaN 与 NaN 相同），整数 ID/计数严格一致；若放宽浮点容差须记录原因和实际值。
3. 统计 JSON 的旧字段，忽略自由说明和可变 ROOT 文件路径；PyROOT 读取既有树的各个旧数值分支与对应 CSV 逐项对照，包括 NaN。不能用 ROOT 文件整体哈希替代数值回读。

`--self-test` 覆盖增加列、NaN、数值变化、计数变化、缺失列/行/文件等。已用 Windows Python 执行通过，修改前批次的自身 CSV/JSON/电势哈希比较也通过；`--skip-root` 仅作无 PyROOT 环境的局部检查，**不得据此宣布关键回归通过**。完整前后回归在同一既有 WSL `hep_env` 中执行，结果应明确记录。Phase 0 未通过关键回归前不实施 Phase 1。

## 6. Phase 1 验收原则

- 匀强 E、B=0 的 Magboltz 参数扫描报告实际 E 值、气体条件、速度 cm/ns、扩散 cm^(1/2)、电离与附着 cm⁻¹，并检查有效系数为二者之差；宏观表不是微观碰撞事件记录。
- 连续微观雪崩的观察面必须经实际安装 API 证明其初始电子身份与穿越，不重启同一电子。记录缺失、重复穿越、边界损失、提前倍增和不可判定。统计效率时必须报告明确分子、分母和不确定度。
- 漂移时间与匀强场估计 `d/|v|` 只作量级核查；对称几何/相同工作电压下的 A/B 比较须有跨样本统计不确定度，不强行要求旧不对称 HV/Ed 结果一致。
- 各注入模式、HV/Ed 扫描、单/双面工作场必须保存实际电势（关闭面包括 Mesh/Cathode 电压）和完整零收集事件。无实际粗细 FEM 网格时不宣称网格收敛；不把单电子阳极到达时间等同实验读出时间。

## 7. 已执行的 Phase 0 与 Phase 1 验收（2026-12-03 至 12-04）

使用现有 Ubuntu WSL `hep_env`，Python 3.12.13、ROOT/PyROOT 6.38.04、CMake 3.28.3、C++ GNU 14.3.0、`/home/thoriatong/garfieldpp/install`。项目初始没有 Git 仓库。源码备份在 `archive/refactor_phase0_before_20261203_1796289731/`。ANSYS 原始导出和 APDL 均保留。

| 测试 | 结果 | 证据路径（相对项目根目录） |
|---|---|---|
| Phase 0 单电子 + HEED 固定种子前后全部旧字段、端点、场图、ROOT | VERIFIED，atol=rtol=0 | `results/07_verification/phase0/phase0_after_20261203_1796290202_regression.log` |
| Field 直接解、实际电极电势、材料和回读 | VERIFIED，328160 节点/223906 单元，基准最大差 5.23e−12 V | `results/07_verification/phase0/phase0_after_20261203_1796290202_single/case/fieldmap_validation.json` |
| 场区均值检查及镜像/闭合 | VERIFIED，A/B 体区漂移平均 3510.754/1016.218 V/cm，放大平均轴向 61906.94/66648.74 V/cm | 同批 `csv/field_runtime_validation.json` |
| 对称工作条件 | VERIFIED（场图采样），放大区最大向量差 259.75 V/cm，漂移区 0.000323 V/cm | `results/01_field_validation/phase0_after_20261203_1796290202_field_symmetric/csv/field_runtime_validation.json` |
| A-only、B-only 零电压侧 | VERIFIED，关闭侧采样电势、电场均为零 | 同前缀 `_field_a_only` / `_field_b_only` |
| 全项目 CMake Release 构建、CTest、Python unittest 和回归工具自测 | VERIFIED，四个程序及测试目标编译，1 个 CTest、16 个 Python unittest、2 个回归自测通过 | `results/07_verification/phase1/phase1_software_tests_1796350515/` |
| 最终分析模块历史配置兼容及 ROOT 复核 | VERIFIED，新增旧配置回读测试后 17 个 unittest 通过，Phase 0 旧物理统计与 Phase 1 全部每面统计精确一致 | `results/07_verification/phase1/phase1_reanalysis_1796353807/` |
| Phase 1 连续输运前后严格回归 | VERIFIED，A/B 各 8 个原始事件，4581/11453 端点及旧 ROOT 字段精确相同 | `results/07_verification/phase1/phase1_regression_1796350168/regression.log` |
| Phase 1 最终配置下已有 HEED 功能严格回归 | VERIFIED，1 条径迹、2 面、21 簇、29 电子及旧 ROOT 精确相同 | `results/07_verification/phase1/phase1_final_heed_1796353070/regression.log` |
| HV 扫描、Summary 级别、A-only、放大区入口 | VERIFIED，650/660 V，各点 2 注入 | `results/06_parameter_scans/phase1_hv_1796350190/` |
| Ed 扫描、Debug、B-only、Mesh 上游 | VERIFIED，1000/1500 V/cm，各点 2 注入，记录并独立核对 primary path | `results/06_parameter_scans/phase1_ed_1796350190/` |
| 对称 AB 深度扫描、Standard | VERIFIED，HV 双面 650 V、Ed 双面 3500 V/cm，0.25/0.75，8 事件/面/点 | `results/06_parameter_scans/phase1_depth_1796350190/` |
| 漂移速度/效率分解与对称样本比较 | VERIFIED（小样本筛查） | `results/07_verification/phase1/phase1_physics_validation_20261204.json` |
| 原装 Magboltz 低场 | VERIFIED，1000/3500 V/cm，全部 2 点及 ROOT 回读 | `results/02_gas_transport/phase1_gas_installed_low_1796350274/` |
| 局部 FORMAT 修正 Magboltz 五点扫描 | VERIFIED（指定局部库），1000/3500/65000/70000/87500 V/cm，5 点及 ROOT 回读 | `results/02_gas_transport/phase1_gas_local_scan_1796350860/` |
| 原装 Magboltz 高场 | BLOCKED，本机 SST 格式化输出运行错误 | `results/07_verification/phase1/phase1_gas_current_20261203_1796290764/logs/pipeline.log` |
| 网丝实际几何、ANSYS 网格收敛、全域局部场峰值 | PARTIAL，已有场图采样，缺少真实编织模型与第二套细化网格 | 当前 `field/maps/B2B_3mm` |
| 新的完整 HEED 径迹/权重场/Ge 动态响应/APV25 定时 | DEFERRED | 六层长期设计 |

### 7.1 连续输运的回归纠错与物理量

开发初次开启原生 `EnableDriftLines(true); SetCollisionSteps(1)` 后，A 面第 2 个注入旧值 ne=1030 变为 695。检查本机 `AvalancheMicroscopic.cc` 的 `nColl%100` 方向归一化及细分漂移线 `nColl=0`，确认观察方式改变了步进相关浮点行为。改用 `SetUserHandleStep` 的连续 pre-step 记录，保留原生端点存储方式。在当前 CPU Normal 版本按完整 seed 初态和顺序归属路径，检验时间单调性并附上原生末点。保留旧开发批次并于 `phase1_callback_1796350086` 恢复两事件精确端点，随后全 8+8 固定种子回归通过。

默认工作点样本（A/B 独立）：

| 量 | A | B |
|---|---:|---:|
| 注入 | 8 | 8 |
| 初始电子到达 pre | 8 | 8 |
| 初始电子到达 post | 7 | 6 |
| 阳极有收集 | 7 | 6 |
| 平均有效增益 ± SEM（所有注入） | 547.50 ± 168.21 | 1387.75 ± 548.34 |
| 有 post 上游电离的事件 | 3 | 2 |
| 从上游过 post 的子代 | 3 | 2 |

效率分解两面均一致，条件透网率和总初始电子透过率在源批次中分别给出 Wilson95 区间。真实碰撞材料 ID 仍不可用，撞网分类为几何推断。起点至 pre 统计面距离 0.1495 cm，使用原装 Magboltz 匀强名义漂移速度估计 A=14.6328 ns、B=38.1108 ns，实际首达 pre 均值 A=14.5804±0.0746 ns、B=37.5506±0.4314 ns（SEM），相对差 −0.36% / −1.47%，通过预设的 10% 量级筛查。该容差是本项目观察标准，非通用物理精度。两个对称深度点的初始透过、全分母增益及条件首达时间双侧精确置换检验 p 值均 ≥0.05（p 最小约 0.0801），小样本未解析出差异，不能据此认定精确对称。三组扫描不以预设趋势验收。

### 7.2 Magboltz 高场格式修正的独立证据

本机 `/home/thoriatong/garfieldpp/Magboltz/magboltz.f` 第 14023 行 SST `FORMAT` 中 `F9.2' +- '` 缺少逗号；在 `WRITE(6,23)` 输出时原装库 Fortran 运行异常退出。`scripts/build_magboltz_format_fix.py` 复制源码到独立 results 目录并只插入这一逗号，用原构建记录的 `/usr/bin/f95 -O3 -DNDEBUG -fPIC -std=legacy` 和同一 SONAME 编译，没有更改原始文件或安装库。编译与源/库 SHA-256 记录在 `results/02_gas_transport/phase1_local_magboltz_1796350244/local_magboltz_manifest.json`。该目录中的文件是独立运行产物。

首次尝试 `LD_LIBRARY_PATH` 被原装 ELF 的 RPATH 覆盖，预执行 `ldd` 校验阻止了错误来源计算。最终 `B2B_MAGBOLTZ_LOCAL_LIB` 使用单进程 `LD_PRELOAD` 并核实 `ldd` 解析路径及哈希，再运行气体扫描。1000/3500 V/cm 两行（含误差与 NaN）与原装库低场对照文本逐字段完全一致，复核证据 `results/02_gas_transport/phase1_gas_local_scan_1796350860/low_field_comparison.json`。重新读取原装源码和库的 SHA-256，均与构建修正副本前一致。高场运行的实际值如下。

| E (V/cm) | v (cm/ns) | D_L (√cm) | D_T (√cm) | α (cm⁻¹) | η (cm⁻¹) | α−η (cm⁻¹) |
|---:|---:|---:|---:|---:|---:|---:|
| 1000 | 0.00392277 | 0.0107813 | 0.0104564 | 0 | 0 | 0 |
| 3500 | 0.0102168 | 0.00819551 | 0.0127992 | 0 | 0.00951716 | −0.00951716 |
| 65000 | 0.0193865 | 0.0116542 | 0.0138943 | 803.932 | 24.3731 | 779.559 |
| 70000 | 0.0205700 | 0.0106748 | 0.0133688 | 920.228 | 21.5199 | 898.708 |
| 87500 | 0.0245825 | 0.0110092 | 0.0118813 | 1358.756 | 16.6185 | 1342.138 |

高场选择覆盖 65000/70000 V/cm 名义放大场及约 69.3 kV/cm 体区采样最大值，上界为 87.5 kV/cm，有限采样不代表网丝附近全域极值。原生相对 MC 误差保存在 CSV/ROOT，零测量率的相对误差为 NaN，α−η 未假定独立误差。请求碰撞单位 1（10^7），内部可能自动增加碰撞/reiteration；本机 Magboltz RM48 默认种子接口未公开，保存扫描顺序及全日志。修正后的高场值为局部数值验证，原装库高场维持 BLOCKED。

额外实际运行 `python -B analysis/gas_transport.py plan --field-validation results/07_verification/phase1/phase1_regression_1796350168/csv/field_runtime_validation.json --collisions 1 --output results/02_gas_transport/phase1_gas_plan_from_actual_field_20261204.json`。从 320 个体区采样点的最大电场 69296.8145 V/cm 生成 500–87500 V/cm 的 11 点计划，并包括全部四个名义漂移/放大场。本轮实际计算的是前表所列五点，其余计划点未运行。

### 7.3 可复现运行示例

使用已有 `hep_env` 或让脚本探测它，设置 `B2B_CONDA_ENV=hep_env` 和 `GARFIELD_INSTALL=/home/thoriatong/garfieldpp/install`。省略 `B2B_RUN_ID` 可得到的新目录，避免覆盖上述实测批次。

```bash
B2B_EVENTS=8 bash scripts/run_validation.sh
B2B_EVENTS=1 B2B_HEED_MODE=avalanche bash scripts/run_heed_validation.sh
python tests/regression.py --single-before results/07_verification/phase0/phase0_before_20261203_1796289731_single --single-after results/07_verification/phase1/phase1_regression_1796350168
python3 scripts/run_scan.py --axis hv --values 650 660 --active-sides A --events 2 --start-mode amp_entry --output-level summary
python3 scripts/run_scan.py --axis ed --values 1000 1500 --active-sides B --events 2 --start-mode mesh --output-level debug
python3 scripts/run_scan.py --axis depth --values 0.25 0.75 --active-sides AB --hv-a 650 --hv-b 650 --ed-a 3500 --ed-b 3500 --events 8
B2B_GAS_FIELDS=1000,3500 B2B_MAGBOLTZ_COLLISIONS=1 bash scripts/run_gas_transport.sh
B2B_MAGBOLTZ_LOCAL_LIB="$PWD/results/02_gas_transport/phase1_local_magboltz_1796350244/libMagboltz.so.11" B2B_GAS_FIELDS=1000,3500,65000,70000,87500 B2B_MAGBOLTZ_COLLISIONS=1 bash scripts/run_gas_transport.sh
```

独立编译新副本时可执行（必须使用新的 output 目录）：

```bash
python3 scripts/build_magboltz_format_fix.py --source /home/thoriatong/garfieldpp/Magboltz/magboltz.f --installed-library /home/thoriatong/garfieldpp/install/lib/libMagboltz.so.11.19 --output results/02_gas_transport/local_magboltz_new
```

## Phase 2 实际新增验收（2026-12-04）

完整证据及结果见 [PHASE2_REPORT.md](PHASE2_REPORT.md)，[几何审查](phase2_geometry_validation.md)，[源码指南](source_reading_guide.md)。不覆盖 Phase 0/1 的原记录。

- `phase2_transport_regression_1796377912/regression.log`：16 事件/16034 旧端点精确回归；后续才运行 2C。
- `phase2_legacy_heed_regression_20261204/regression.log`：同基准 1 条径迹、21 簇、29 电子、原 ROOT 数值逐项一致。
- `phase2_software_tests_1796378787/`：完整构建、CTest 1/1，最终 Python 24/24、回归自测 2/2。包括模拟缺值、零事件、源归属、重复穿越、前缀截断拒绝和协方差闭合。
- `phase2_gas_1796377170`：19 点宏观气体，局部 FORMAT-only 修正库；`phase2_gas_consistency_20261204.json` 核对三种实际 gas、原库/源码、动态库路径。无完整高场微观和宏观数值等价证明。
- `phase2_refpilot_1796377938` + `phase2_ref64_1796378447`：实际 80/面，四统计面、实际全部电离区域与局部场；3 个一维 scan（各两点16初级），对应 ROOT 及 `phase2_single_comparison_delivery_20261204`。初级 5µm post 两面 64/80，pre 时间差约 2.16 个 SEM 待独立验证，较大样本与 FEM 收敛未完成。
- 独立 HEED：四个各10000及固定入射参数1000 μ 子；`phase2_primary_comparison_20261204` 与有限窗口泊松参考；`phase2_primary_reproducibility_20261204.json` A/B/AB 各256 条固定种子全部 CSV 字段精确复现。真实局域能量沉积受限，使用转移能量明确标记。
- 完整 μ 子：`phase2_muon_smoke_{A,B,AB}_8857`（共同成本样本）、`phase2_muon_prefix_{A,B,AB}_event0`（无筛选共同完整首事件）、`phase2_muon_B_1796378377`（无筛选3条 B-only）。对照 `phase2_muon_smoke_comparison_8857_final` 与 `phase2_muon_comparison_event0`。两更长父批次成本停止 exit143、保留失败状态及数据，只在独立校验成功的前缀上分析。禁止将共同 n=1 的时间量作为探测器性能；B 3 条实际协方差闭合验证公式，不估精确分辨率。
- 真实 2/3.5 mm 场图目录空；真实几何及细网格收敛 BLOCKED。Phase 3 权重场、Ge 动态响应与 APV25 DEFERRED。

最终输出持久化改进额外回归：`phase2_muon_checkpoint_repro_B_8857/checkpoint_regression.json`，4 个 CSV 完全同 SHA-256（10 seed、35626 arrivals、2 event-side、1 paired）；ROOT 回读通过，实际 timeout 和 raw-arrivals 参数写入。最终整体构建与测试见 `phase2_final_validation_retry_20261204`。

## 2026-12-05 Phase 0–2 续验收及 PSI π−

详见 [PHASE02_PSI_VALIDATION_20261205.md](PHASE02_PSI_VALIDATION_20261205.md)；完整构建、CTest、固定种子新旧 CSV/ROOT、原始场图 SHA、29 个 Python 测试及物理统计均有独立日志/数据。新增 π− 350 MeV/c 初级 4×10000、实际三种供电同源完整事件先跑 event 0/1；不足以估计正式时间分辨率。实际网丝局部 FEM 抽样、周期性及近网镜像差异与原同网格直接解检查分开；没有真实 2/3.5 mm、独立 Single MM/同几何细化场图，仍 BLOCKED。Layer 5/6 DEFERRED。

## 2026-12-08 生产管理及完整共同样本

见 [PHASE02_CAMPAIGN_20261208.md](PHASE02_CAMPAIGN_20261208.md)。603 个历史 ROOT 重新通过完整计数/metadata/deep 端点标志核验，0 error；200 共同事例的四个统计树独立逐行回读，11 个 TCanvas/PNG/SVG，实际 2→11 连续样本的前后比较绘图软件验证。Python unittest 35/35、历史固定种子回归与扩展旧字段通过。真实 manifest 预览精准六个缺失工况，严格 203 连续请求拒绝，原始场图、物理核心、冻结输入及 manifest 不变。未进行任何新微观雪崩生产；28800 s 重试由用户手动运行，不能标记为已生产完成。
