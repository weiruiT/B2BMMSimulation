# B2BMM_Simulation — Phase 2 开发与验收报告（2026-12-04）

## 摘要与物理边界

本轮以当前实际 WSL 仓库 `/home/thoriatong/workplace/B2BMM_Simulation` 的干净起始版本 `5780535fef3fcfe18283ff7304366125232b47e4`（feature/signal_response）为基准。原 Phase 0/1 的集中配置、四个单位势基底、直接解验证、固定随机数回归、连续微观步进观测和局部 Magboltz FORMAT 修正均保留。没有提交/推送 Git、修改正式场图、历史结果、系统库或 Conda 环境。

**本阶段输出是本征气体电离及电子到达响应，不是感应电荷/电流、APV25 定时或实验探测器时间分辨率。** 所有结果使用当前理想 PCB/网丝参考 FEM。较高增益下各初级电子独立雪崩、无空间电荷的模型必须谨慎使用。真实几何/网格收敛尚未解决。

## 1. 基准、环境与关键门槛

开始时审查 AGENTS、README、Phase0/1 报告与 VALIDATION、各源码/入口。原单电子与已有 HEED 路径不按软件形式重写。环境仍为 /home/thoriatong/miniforge3/envs/hep_env，ROOT 6.38.04、Python 3.12.13、GNU C++ 14.3.0、CMake 3.28.3，Garfield++ install 在 /home/thoriatong/garfieldpp/install，Magboltz 11.19。可用 3 mm 网格 328160 节点、223906 四面体；保留同一地图与配置。

- **VERIFIED 关键 Phase 2A gate**：`results/07_verification/phase2/phase2_transport_regression_1796377912/regression.log`，与 Phase 0 原始 8/面单电子对照，atol=rtol=0，A/B 各 8 事件、4581+11453=16034 端点、旧 CSV 与 ROOT 的所有旧字段精确相同。确认后才接入 2C 的共享输运。
- **VERIFIED 原 HEED**：`results/07_verification/phase2/phase2_legacy_heed_regression_20261204/regression.log`，与 Phase 0 原始 1 条 μ 子径迹、21 簇、29 电子及 ROOT 数值精确一致。第一次同物理条件但 timeout=3600 与基准 900 不一致被回归工具拒绝；第二次误用 B2B_HEED_EVENTS 得到 4 条请求，停止该次进程，原目录保留；第三次使用 B2B_EVENTS=1、900 秒完成严格对照。没有将失败检查写为通过。
- **VERIFIED 软件测试**：`results/07_verification/phase2/phase2_software_tests_1796378787/`，实际 CMake 配置与完整构建，CTest 1/1，通过 22 个 Python unittest（包括已有 17 个）、回归工具自测 2/2。新增测试覆盖初级/子代唯一穿越、区域分离、零初级、零收集、缺侧、等权合并二阶矩、共同集合、协方差闭合、分位数。ROOT 新输出复核条目数及指定抽样字段；旧回归全字段逐项验证。样本为软件证据，不等同完整物理校准。

## 2. Phase 2A — 气体和连续输运

### 2.1 宏观/微观气体配置（VERIFIED）

`phase2_gas_consistency_20261204.json` 实际读取各运行配置及 ldd。气体均 Ar/CO₂/CF₄ 45/15/40、293.15 K、760 Torr、无 Penning。宏观与微观及独立 HEED 使用相同 libGarfield.so.0.3 和 ROOT 6.38。微观碰撞表初始最大能量 200 eV（本机自动范围调整依库行为），宏观为匀强场 swarm。微观/HEED 用原装 libMagboltz.so.11；宏观显式 LD_PRELOAD 已有项目内局部 Fortran FORMAT 修正库。实际核实其与原始源码只差打印 FORMAT 的一个逗号，原始 Magboltz 源码 SHA-256 `e19195a48d8b2cda28e863878a1a5808205a75f5a3418abaffbb8a25472dbc3c`、原安装库 `aac50afb89939e7e7af0fc9640e2d8360d306374b4f820515d79025d3aec2138` 保持 Phase 1 值。Phase 1 原装/修正低场精确比较已通过；未声称完整高场微观与宏观数值等价。

`results/02_gas_transport/phase2_gas_1796377170` 实际完成 19 点，100–10000 V/cm 与 40000–150000 V/cm，参考及局部场范围；每点请求 1 个 Magboltz 碰撞单位（10^7 请求，实际内部计数可不同），零磁场。原生相对误差和 NaN 保留、有效 α−η 不伪造误差协方差。曲线连接实际离散点，未填造中间场。ROOT `root/gas_transport.root`、`gas_transport_distributions.png/.pdf`。

| 场 (V/cm) | vd (cm/ns) | D_L / D_T (√cm) | α / η / α_eff (1/cm) |
|---:|---:|---:|---:|
| 3500 | 0.01021579 | 0.007797 / 0.012947 | 0 / 0.006346 / −0.006346 |
| 76000 | 0.02195783 | 0.011050 / 0.012792 | 1068.07 / 19.65 / 1048.43 |
| 150000 | 0.03842490 | 0.008864 / 0.010812 | 2850.54 / 7.96 / 2842.58 |

3500 V/cm 漂移速度原生相对误差 0.0339%，η 的相对误差 50%，注意低附着计数精度有限。76000 V/cm 的 α 相对误差 0.265%、η 1.60%。均匀放大层估计 exp(1048.43×0.010) 约 3.6×10⁴，实际孔附近场、收集、附着及不同路径使实际增益不同；不能把该公式当正式倍增模型。宏观计算约 14 分钟全流程，图表误差来源为原生 Magboltz 统计；未验证全部 E 区间连续微观率。

### 2.2 Mesh 与电离（VERIFIED 所定义的观察量；实际材料 ID PARTIAL）

`ElectronTransport::simulate` 是单电子及 μ 子共享的唯一连续电子雪崩入口。保持原生 CPU Normal 步进 callback，不切断/重置轨迹；逐轨迹 seed-state partition 和初始 ID 检查。无直接父 ID，后代指同一初级雪崩所有非初级轨迹。重复穿越只计一次，出生于 post 下游不计穿越。四面在同一事件内测量：距网丝外/内包络分别 2/5/10/20 µm，post 上游并不等同真正漂移区。电离分 drift/mesh/amp/outside，查询同一点局部场，保留 status 与坐标/时间。撞击材料身份仍 inferred，夹区内往返无法解析。示例：参考先导 A 的 16 个事件，2/5/10/20 µm 初级 post 标志计数 12/11/11/11，5 µm 产额 0.875±0.180；20 µm 产额 2.938±0.863，说明 post 下移后可能计入放大区已出生的子代。该观察不是物理 Mesh 透过率随位置改变的结论。

### 2.3 几何与网格（VERIFIED 审查；真实结构及收敛 BLOCKED）

见 [phase2_geometry_validation.md](phase2_geometry_validation.md)。同层正交圆柱轴交、VADD 合并并从气体扣除，非真实织法。325/in, pitch 78.154 µm、wire 23 µm、Ge 等效面至内网丝面 100 µm，漂移间隙从外网丝包络到阴极计 3 mm。原 PCB 为均质 2 mm 介质、两表面 0 V，真实 70 µm、Pad/Ge 电学/过孔及内部接地并未独立建模。实际 2 mm、3.5 mm 上游场图目录为空；不得替代。缺第二套同几何真实更细网格。正式场图不修改；另行 ANSYS 收敛任务的输入、取样量和验收遵循上述文档。

## 3. Phase 2B — 独立初级电离（VERIFIED，局域能量沉积 PARTIAL）

独立气体板层 TrackHeed（不载入有限元电势，不做雪崩），单面 A/B 或双面共享 μ 子位置、方向、动量与绝对时钟；每事件每侧派生种子。启用 HEED δ 与 photon reabsorption，不模拟固体材料散射，B 到达时刻包含上述材料区段的按 βc 飞行时间。核对本机 TrackHeed 源码：团簇 energy 是转移能量，导电电子位置/时间由 HEED 生成；delta transport 开启时最终导电电子能量及方向是未填充字段（记录 placeholder，不作为 δ 初态）。C++ 后续使用项目设定 0.1 eV 各向同性热化种子；没有重复计算 δ 沉积。局部实际沉积不能由能转移简单代替（可能有逃逸次级），因此该量 PARTIAL。

各批次 C++ 实际径迹数及运行耗时，不含建构/ROOT 写入：

| run（均已完成） | 研究条件 | μ 子条数 | C++ s |
|---|---|---:|---:|
| phase2_primary_ab3_1796377612 | AB 3 mm/1 GeV/c/0° | 10000 | 10.386 |
| phase2_primary_a2_1796377612 | A 2 mm/1 GeV/c/0° | 10000 | 3.825 |
| phase2_primary_a35_1796377612 | A 3.5 mm/1 GeV/c/0° | 10000 | 6.142 |
| phase2_primary_angled_1796377612 | AB 3 mm/1 GeV/c/30°, φ45° | 10000 | 11.783 |
| phase2_primary_b_fixed_1796378509 | B 3 mm/2 GeV/c/20°, φ90°, fixed anchor | 1000 | 0.902 |

合计 41000 μ 子研究记录（不同条件使用同基础种子，不当作独立合并的单条件样本）。ROOT 主样本 20000 event-side、240298 clusters、605365 conduction electrons、220298 spacings、10000 paired event。A/B 源初态和飞行时钟、计数、簇/电子唯一键、能量转移加和、最近距离及 ROOT 回读均实际验证。`primary.root`、`primary_distributions.png`、`primary_joint.png`（AB）。每事件包括零簇/零初级。

### 3.1 与解析近似比较

单位长度 λ 由实际 HEED GetClusterDensity 返回；均匀泊松仅作参考（λ=39.9442/cm，1 GeV/c），E[N]=λL，P0=exp(−λL)。相邻完整簇间距有限窗口权重 (L−s) exp(−λs)；最近簇法向距离有簇条件截断指数。下表实际均值±SEM（簇/导电电子）：

| 条件 | path (cm) | 簇数 | 电子数 | λL |
|---|---:|---:|---:|---:|
| 2 mm A | 0.20000 | 8.0277±0.0282 | 20.231±0.320 | 7.9888 |
| 3 mm A | 0.30000 | 12.0038±0.0350 | 30.344±0.450 | 11.9832 |
| 3 mm B | 0.30000 | 12.0260±0.0344 | 30.192±0.427 | 11.9832 |
| 3.5 mm A | 0.35000 | 13.9810±0.0372 | 35.490±0.474 | 13.9804 |
| 3 mm 30° A | 0.34641 | 13.8289±0.0372 | 34.569±0.425 | 13.8370 |
| 3 mm 30° B | 0.34641 | 13.8519±0.0371 | 34.390±0.472 | 13.8370 |
| B 2 GeV/c 20° | 0.31925 | 13.9790±0.1169 | 34.107±1.305 | 13.7691 |

3 mm 正入射实际 A/B 密度约 40.013/40.087 cm⁻¹；A−B 簇数差 −0.0222±0.0489，电子数差 +0.1523±0.6244（同事件配对 SEM，分别 z=−0.45/+0.24），无显著不相容。相邻间距 A/B 均值均约 0.02271 cm；有限窗口预测约 0.02276 cm。最近簇 A/B 分别 0.02487 / 0.02477 cm，截断指数 0.02503 cm；最终导电电子最近距 0.02483 / 0.02470 cm，不能以簇位置代替其位置。A/B 平均每径迹转移能量为 1025.06±34.77、997.61±28.57 eV（重尾），不称实际局域沉积。3 mm 两面零簇、零电子均 0/10000，Wilson95 上限 0.000384，预测 P0 6.25×10⁻⁶ 不可在该样本精确区分。2 mm A 实际零簇、零电子 2/10000，Wilson95 [0.00005485,0.0007290]；保留相应事件。角度结果使用实际 L=gap/|cosθ|，非错误使用法向长度。没有强制泊松分布、没有声称跨全部物理谱严格拟合。对照图/数据在 `results/04_primary_ionisation/phase2_primary_comparison_20261204/primary_path_scaling.png`、`primary_poisson_comparison.png`、`primary_comparison.json`。

## 4. Phase 2C — μ 子本征响应（软件端到端 VERIFIED；性能统计 PARTIAL）

`run_muon_response.sh` 做实际电势叠加、场图验证、冻结 HEED 源和气体宏观表一致性检查，`muon_response.cc` 遍历源电子，每个独立调用共享连续输运，以 event/side/cluster/electron 派生固定种子。保留关闭侧与未输运源电子；无初级/零增益/无信号不丢事件。在共同绝对时钟汇总最近簇名义时刻、首次 pre/post、首次全部/放大区电离、首/均/末收集时间、等电荷重心、内部总体 RMS。各观测量原生有效集、共同有效集及有符号阶段差协方差均提供，无定义 NaN/null。协方差闭合已在软件测试检查；样本量不足时不报告样本方差。分析实际每个初级电子全部收集时刻复算 first/mean/last/RMS，归属与源位置/时刻对应。

三种实际工作电场均通过同一成本受控低初级电子数事件 8857（源 AB 3 mm 样本中最小总初级数且两侧均有：5+5）。实际供电 760 V 幅值（−760 V 电势）、3500 V/cm，导通阴极 −1810 V；关侧 Mesh/阴极均 0 V，非单纯跳过另一侧。对比同时包含 A/B 实际关闭、AB 单面投影、AB 联合。ROOT 每运行 `root/muon_response.root` 及 `muon_timing.png`；五范围回读及共同 IDs 对比在 `results/05_muon_response/smoke_8857/phase2_muon_smoke_comparison_8857/`。

| 范围 | N_collected | charge (fC) | T_first (ns) | charge centroid (ns) | 单事件内部 RMS (ns) |
|---|---:|---:|---:|---:|---:|
| actual A-only | 40398 | 6.472473 | 7.289147 | 18.129084 | 8.097757 |
| actual B-only | 35626 | 5.707914 | 8.439464 | 18.630503 | 5.528168 |
| AB 分析 A | 40398 | 6.472473 | 7.289147 | 18.129084 | 8.097757 |
| AB 分析 B | 35626 | 5.707914 | 8.439464 | 18.630503 | 5.528168 |
| AB 联合 | 76024 | 12.180387 | 7.289147 | 18.364056 | 7.016313 |

该单事件 A/B 中 5/5、3/5 初级 post，后代穿越数 4/3、产额 9/6，全初级收集总增益 8079.6、7125.2。AB 单侧投影与 actual 对照逐个观察量相同（当前 reference 静电理想接地屏蔽下此事件的结果，不能推广到真实 Ge 或全部几何）。A 库 ne=40398，B ne=35627 但实际 B 阳极收集 35626；保持区别。单雪崩最大收集 27282。AB 运行 transport C++ elapsed=530.839s/10 初级；A=322.432s/5，B=232.565s/5，实际受不同随机增益主导，并行运行也有 CPU 成本。单个电子时间分布很宽（各电子产生 z 不同），联合内部 RMS 不是跨 μ 子事件的时间分辨率。**n=1 不足以估计时间分辨率**。成本受控样本不用于无偏总体性能。最大雪崩暴露，未任意截断。

## 5. 代码结构及文件清单

| 变更 | 文件 | 职责 |
|---|---|---|
| 修改 | CMakeLists.txt, scripts/run_validation.sh, src/single_electron.cc, src/heed_track.cc, tests/test_transport.cc | 新入口、共用已有输运/板层；旧模式及基准不变 |
| 新增 | src/ElectronTransport.hh, src/PrimaryIonisation.hh, src/primary_heed.cc, src/muon_response.cc | 一次连续雪崩、多统计面与电离、独立板层、真实事件循环 |
| 新增 | scripts/run_primary_heed.sh, scripts/run_muon_response.sh | 独立命令，快照、实际场图验证、输出与状态 |
| 新增 | analysis/phase2_common.py, phase2_primary.py, phase2_primary_compare.py, phase2_single.py, phase2_single_compare.py, phase2_muon.py, phase2_compare_muon.py, phase2_gas_audit.py, phase2_extract_prefix.py, plot_gas_transport.py | 物理分析、ROOT 序列化/回读、统计、图表及不可变前缀提取 |
| 新增 | tests/test_phase2.py, tests/fixtures/phase2_geometry/geometry.txt | 可独立软件验证及合成几何（不用于正式模拟） |
| 文档 | README.md, docs/architecture.md, docs/physics_design.md, docs/coordinates_and_units.md, docs/data_schema.md, docs/VALIDATION.md, docs/PHASE2_REPORT.md, docs/source_reading_guide.md, docs/phase2_geometry_validation.md | 审查/运行/状态/公式/源码定位 |

[源码阅读指南](source_reading_guide.md) 含核心函数行号及真实调用顺序， [数据格式](data_schema.md) 含 ROOT schema。原始 Primary 数据位于冻结源 ROOT/CSV，响应元数据持久化其 SHA-256 关联。各 run_id 单独目录，主要逻辑集合 Metadata / PrimaryClusters / PrimaryElectrons / ElectronTransport / MuonEvents / MuonPaired / TimingSummary / AvalancheSummary / ScanSummary；原有 ROOT 格式保持。

## 6. 实际命令与复现

使用 WSL 项目目录。示例命令若重跑省略原 run ID 或用新的 ID，不能覆盖历史。初级、气体、输运命令在 README 已列。下列为实测工作点及设定（seed、完整命令环境及二进制 SHA 保留在各 run_parameters.json、environment.json、logs）。

```bash
export B2B_CONDA_ENV=hep_env GARFIELD_INSTALL=/home/thoriatong/garfieldpp/install
B2B_MAGBOLTZ_LOCAL_LIB="$PWD/results/02_gas_transport/phase1_local_magboltz_1796350244/libMagboltz.so.11" \
 B2B_GAS_FIELDS=100,200,500,1000,2000,3500,5000,7500,10000,40000,50000,60000,65000,70000,76000,87500,100000,125000,150000 B2B_MAGBOLTZ_COLLISIONS=1 bash scripts/run_gas_transport.sh
B2B_EVENTS=10000 B2B_PRIMARY_SIDES=AB B2B_HEED_SEED=20261202 bash scripts/run_primary_heed.sh
B2B_EVENTS=10000 B2B_PRIMARY_SIDES=A B2B_PRIMARY_GAP_A_MM=2 bash scripts/run_primary_heed.sh
B2B_EVENTS=10000 B2B_PRIMARY_SIDES=A B2B_PRIMARY_GAP_A_MM=3.5 bash scripts/run_primary_heed.sh
B2B_EVENTS=10000 B2B_PRIMARY_SIDES=AB B2B_THETA_DEG=30 B2B_PHI_DEG=45 bash scripts/run_primary_heed.sh
B2B_EVENTS=1000 B2B_PRIMARY_SIDES=B B2B_THETA_DEG=20 B2B_PHI_DEG=90 B2B_MOMENTUM_EV=2000000000 B2B_PRIMARY_X_CM=.001 B2B_PRIMARY_Y_CM=.002 bash scripts/run_primary_heed.sh
B2B_PHASE2_DIAGNOSTICS=1 B2B_EVENTS=8 B2B_OUTPUT_LEVEL=standard bash scripts/run_validation.sh
B2B_HEED_MODE=avalanche B2B_EVENTS=1 B2B_TIMEOUT=900 B2B_HEED_SEED=20261202 bash scripts/run_heed_validation.sh
python tests/regression.py --single-before results/07_verification/phase0/phase0_before_20261203_1796289731_single --single-after results/07_verification/phase2/phase2_transport_regression_1796377912
python tests/regression.py --heed-before results/07_verification/phase0/phase0_before_20261203_1796289731_heed --heed-after results/07_verification/phase2/phase2_legacy_heed_regression_20261204
B2B_PHASE2_DIAGNOSTICS=1 B2B_HV_A=760 B2B_HV_B=760 B2B_ED_A=3500 B2B_ED_B=3500 B2B_EVENTS=64 B2B_SEED_A=20261204 B2B_SEED_B=20261205 B2B_OUTPUT_LEVEL=summary B2B_TIMEOUT=7200 bash scripts/run_validation.sh
for s in A B AB; do
  B2B_PRIMARY_RUN=results/04_primary_ionisation/phase2_primary_ab3_1796377612 B2B_GAS_RUN=results/02_gas_transport/phase2_gas_1796377170 B2B_ACTIVE_SIDES="$s" B2B_MUON_START_EVENT=8857 B2B_EVENTS=1 B2B_MUON_SEED=20261202 B2B_TIMEOUT=900 bash scripts/run_muon_response.sh
done
python analysis/phase2_compare_muon.py --a-only results/05_muon_response/smoke_8857/phase2_muon_smoke_A_8857 --b-only results/05_muon_response/smoke_8857/phase2_muon_smoke_B_8857 --ab results/05_muon_response/smoke_8857/phase2_muon_smoke_AB_8857 --output results/05_muon_response/new_muon_comparison
```

项目脚本自动 CMake 构建各 target；完整软件测试通过记录在第 1 节。ROOT 分析输出不需要再次雪崩，利用冻结 CSV 可以更改 cohort、复算时间定义。参数扫描仅限真实已有 3 mm 参考场图。

## 7. 最终 Phase 2A 参考统计及参数扫描

完成 16/面先导（20261202/03）+ 64/面的独立追加批次（20261204/05），合计 **80/面、160 初级**，全是 3 mm、760 V、3500 V/cm、mid_drift 注入（z 局部深度 1.5 mm）。实际批次 `phase2_refpilot_1796377938`（全流程约 410 s）与 `phase2_ref64_1796378447`（全流程约 2183 s，两个面并行）。合并分析 `results/03_single_electron/phase2_single_comparison_delivery_20261204/single_comparison.json` 及两张 PNG。该样本与扫描点的 fixed seed 策略不同；各扫描点内部采用固定每面种子，跨点不是独立数据，不能把各线点混成参考样本。

| 量 | A | B |
|---|---:|---:|
| 所有注入数 | 80 | 80 |
| 5 µm pre survival | 80/80 | 80/80 |
| 5 µm 初级 post (总/条件相同) | 64/80 | 64/80 |
| 5 µm 任一谱系 post | 66/80 | 64/80 |
| 阳极收集非零 / 全注入 | 63/80 | 64/80 |
| 阳极收集概率 Wilson95 | [0.6858, 0.8629] | [0.6995, 0.8730] |
| 平均有效增益 ± SEM（含零） | 5023.23±570.80 | 5998.04±709.10 |
| 平均库 ne | 5023.28 | 5998.09 |
| 最大单雪崩 N_collected | 24703 | 34222 |
| pre 到达均值±SEM (ns) | 14.59759±0.02997 | 14.69257±0.03230 |
| 名义均匀场 pre (ns) | 14.63421 | 14.63421 |
| 非零收集条件首达±SEM (ns) | 15.29134±0.03749 | 15.32841±0.03935 |
| 首次电离点场强均值±SEM (kV/cm) | 56.792±1.271 | 56.411±1.159 |
| 放大区首次电离至末电离 (ns) | 0.54934±0.00824 | 0.56126±0.00866 |

相同 5 µm 双面初级 post Wilson95 可由 JSON 复算；各条件和非条件效率明确保留分子分母，初级损失类别、所有注入零增益、ne 及子代产额保留。pre 到达相比名义约 −0.25%/+0.40%。A-B 参考增益 z=−1.07、首达 z=−0.68、初级 post z=0，支持相容性筛查。**pre 到达时刻差 −0.09498±0.04406 ns，约 −2.16 个独立样本标准误**，不能将所有对称性验收声明完全通过；多指标、小样本的边缘差异尚需独立增量、镜像初始条件及更细 ANSYS 网格检查。实际参考 FEM 验证报告 `phase2_ref64_1796378447/csv/field_runtime_validation.json` 显示漂移区平均场约 3513.56571/3513.56608 V/cm，两面反射样本的最大场矢量差 0.000373 V/cm；放大区平均场模约 72388.5/72389.9 V/cm，反射场差最大 304.49 V/cm。不能仅由这个时差断言几何或数值系统偏差。

| offset (µm) | A 初级 post / 谱系 post | B 初级 post / 谱系 post | A 穿越产额 ± SEM | B 穿越产额 ± SEM |
|---:|---:|---:|---:|---:|
| 2 | 69/80 ; 70/80 | 65/80 ; 65/80 | 1.0125±0.0576 | 0.9875±0.0700 |
| 5 | 64/80 ; 66/80 | 64/80 ; 64/80 | 1.1000±0.0788 | 1.1875±0.0960 |
| 10 | 63/80 ; 65/80 | 64/80 ; 64/80 | 1.3750±0.1116 | 1.5875±0.1431 |
| 20 | 59/80 ; 63/80 | 63/80 ; 64/80 | 2.7000±0.2925 | 3.1750±0.3384 |

实际 A 有初级未过、后代成功过 5 µm 面的事件；随统计面向放大区深入，产额显著不同（同一微观事件，不是修改输运）。A/B 电离按物理区域：drift=0/0、mesh=8/9、amp=412292/492191；不能把网孔及 post 上游放大区电离误称漂移电离。记录全部电离点；单点/子代并非独立样本，分析 SEM 以每次种子首电离/发展时间为统计单位，不能把所有碰撞点数量当作独立事件数。

一维扫描均在实际 3 mm map 运行，另一侧真实关断，16 个初级/点。均值和 SEM、阳极非零分母及 Wilson 区间：

| scan | 侧 | 点 | 增益 ± SEM | 收集 n/16 | Wilson95 | transport+analysis 约 s |
|---|---|---:|---:|---:|---|---:|
| HV (固定 Ed3500) | A | 740 V | 4506.44±1315.70 | 11 | [0.444,0.858] | 497 |
| HV | A | 780 V | 11452.75±2270.32 | 15 | [0.717,0.989] | 1189 |
| Ed (固定 HV760) | B | 1000 V/cm | 6677.94±1356.66 | 15 | [0.717,0.989] | 585 |
| Ed | B | 5000 V/cm | 8411.25±2330.29 | 10 | [0.386,0.815] | 882 |
| depth (mid_drift fraction) | A | 0.25 | 5081.06±909.31 | 14 | [0.640,0.965] | 521 |
| depth | A | 0.75 | 5910.06±1343.78 | 15 | [0.717,0.989] | 767 |

实际 scan ID `results/06_parameter_scans/phase2_hv_1796378447`、`phase2_ed_1796378447`、`phase2_depth_1796378447`，每个完成 status、原始工作点、`scan_summary.csv` 与 ROOT ScanSummary；各点具 Phase 2 Ionisations 与 MeshPlanes。扫描不假设或强制接受 HV、Ed 趋势。Ed 5000 的输运时间与气体表实际速度对应，不以“Ed 越大漂移越快”作验收。depth 0.25/0.75 pre 约 7.306/22.108 ns，符合深度量级。

```bash
B2B_PHASE2_DIAGNOSTICS=1 python3 scripts/run_scan.py --axis hv --values 740 780 --active-sides A --ed-a 3500 --ed-b 3500 --events 16 --output-level summary --timeout 7200
B2B_PHASE2_DIAGNOSTICS=1 python3 scripts/run_scan.py --axis ed --values 1000 5000 --active-sides B --hv-a 760 --hv-b 760 --events 16 --output-level summary --timeout 7200
B2B_PHASE2_DIAGNOSTICS=1 python3 scripts/run_scan.py --axis depth --values 0.25 0.75 --active-sides A --hv-a 760 --hv-b 760 --ed-a 3500 --ed-b 3500 --events 16 --output-level summary --timeout 7200
```

1000–10000/面为下一批统计目标，**本轮未达到**。目前 64/面并行耗时 36.4 分钟，粗估单核每注入约 34 s（包括诊断/运行开销，实际依赖增益和机器竞争），1000/面总 CPU 约 19 h、10000/面约 190 h；理想 12 核并行计算仍约 1.6 / 16 h，且须计内存与 ROOT I/O。应分批、不同种子，停止早期分析和采样选择造成误导；不能以扩大采样替代 FEM 几何收敛。本轮大样本 Phase 2A 标为 **PARTIAL**，参考点物理 screening 已实测。

## 8. 最终独立追加软件证据

固定种子重做独立 HEED A/B/AB 各 256 个：`results/07_verification/phase2/phase2_primary_reproducibility_20261204.json`。AB 512 event-side、6217 clusters、16682 electrons；A-only 256/3067/8886；B-only 256/3150/7796。全部字段逐行与原 AB 10000 的同 event/side 前缀精确一致，证明侧面选择未改变同种子的初级源。该验证不是独立统计样本，不纳入 41000 计数。

最终新增前缀不完整行拒绝、不同数学分母测试，原 Python 全套 **24/24**（`results/07_verification/phase2/phase2_software_tests_1796378787/unittest_final_phase2.log`），加 CTest 1/1、回归自测 2/2。实际初级源在 2 mm 中存在零电离事件；软件合成零电离、零增益及单侧缺失场景也实际执行。实际 smoke 8857 活动侧电子/端点原始逐字段比较 `results/05_muon_response/smoke_8857/phase2_muon_smoke_comparison_8857/active_side_raw_comparison.json`：A 5 + 40398 rows、B 5 +35626 rows，actual 与 AB 投影后全部精确一致。新图表、每初级效率/产额/零增益计数与置信区间另见 `results/05_muon_response/smoke_8857/phase2_muon_smoke_comparison_8857_final/`。

## 9. 无筛选 μ 子首事件、长批次成本与协方差实测

为了避免 8857 选择偏差，原先同时启动相同冻结源的无筛选 event ID 0–2 三个工作电场。B-only 完整完成 3 条 μ 子，C++ 2260.707 s、69 个活动初级电子（139 个源电子含关闭面）。AB 与 A-only 达到约 46 分钟，由于活动 AB 包括 139 个初级、实际雪崩成本远超小规模验收预算，在完成共同首事件并独立验证后主动 SIGTERM 停止（两者 exit=143）。原始 `run_status.json` 仍为 failed/transport，另有 `cost_control.json` 标明成本控制原因；未把未完成源事件计成零。三种均没有覆盖历史或删除失败批次。对长批次完整前缀的提取代码先核对全源 ID/数量、全部收集端点再写新目录，实际未完整时拒绝，不假设缺行代表无信号。每个模式的 event0 前缀 ROOT 分别保存在 `phase2_muon_prefix_{A,B,AB}_event0`，父批次范围及哈希保存在新 metadata，不是新虚构模拟。AB event0 实际 29 个源电子和 245640 个收集端点；精确提取时刻只提供包含后续运算的成本上界，不伪报单事件 CPU 耗时。A-only 的两事件前缀因缓冲未写完被拒绝；原文件保留。

无筛选 event0（A 14 簇/15 初级，B 7 簇/14 初级）的实际共同对照 `results/05_muon_response/event0/phase2_muon_comparison_event0/`：

| 范围 | N_collected | charge (fC) | T_first (ns) | charge centroid (ns) | 单事件内部 RMS (ns) |
|---|---:|---:|---:|---:|---:|
| actual A-only / AB 的 A | 102906 | 16.487357 | 1.878021 | 14.722962 | 7.832997 |
| actual B-only / AB 的 B | 142734 | 22.868506 | 4.188696 | 14.407892 | 8.748071 |
| AB joint | 245640 | 39.355863 | 1.878021 | 14.539884 | 8.378337 |

actual A/B 与 AB 投影各活动侧电子及端点数值逐字段完全一致（`active_side_raw_comparison.json`：A 15+102906 行，B 14+142734 行）。两事件（0 与 8857）仅为两个不同条件选样的实际 end-to-end 证据，不作共同总体分布估计。

无筛选 B-only 的 3 个事件（`results/05_muon_response/phase2_muon_B_1796378377`）：
- 初级 69，pre 68，初级 post 54，任一谱系 post 56，后代穿越 31、总产额 85；库 ne=422570，收集 422565。3/3 事件有收集（样本太小不能精确估效率）；最大初级雪崩 N_collected=54434，与场模型和无空间电荷近似的适用性须进一步研究。
- 三事件首到达均值 2.298998 ns、总体 RMS 1.336741 ns、样本 std 1.637166 ns、SEM 0.945218 ns、中位 1.399922 ns、q16/q84 1.337671/3.296288 ns；charge centroid 均值 11.937075 ns，总体 RMS 2.440024 ns、SEM 1.725358 ns。条件和共同链 n=3，极小样本仅演示输出，不作为精确探测器时间分辨率。
- **实际协方差闭合**：有符号阶段差全矩阵和 2.6803130304308 ns²，与同集合首到达样本方差 2.6803130304308 ns² 精确至保存精度相同。不是把阶段标准差平方机械相加；时间最小值可属不同电子/侧。

初级 seed 的效率细分、Wilson 区间、有效增益 SEM、全事件收集率、各区域电离计数在比较器 `seed_metrics` 中输出。轨迹材料/家族显式父 ID 仍为 API 限制；在 μ 子输出中各 seed 归原 HEED event/cluster/electron。同一母事件的 seeds 共享条件，选样和相关性限制简单 binomial/SEM 的总体解释。

### 9.1 生产批次成本控制

下一批建议用更小的独立 run ID、不同事件范围或种子、观测运行耗时后增加 batch size。不要重复全样本 HEED。因为本机默认 C++ ostream 会保留部分尾行，最终源码补充每完整源电子写出其全部收集端点并 flush，且记录 timeout 与 raw_arrivals 请求，保证未来前缀分析可以尽早严格验收；无任何 RNG/轨迹处理修改。保留原历史输出和各运行自身源码/二进制哈希。最终复现实测见第 11 节。

## 10. 阶段验收状态及后续计划

| 任务 | 状态 | 证据与范围 |
|---|---|---|
| 2A.1 气体配置与 19 点宏观扫描 | VERIFIED | 实际气体/库加载/哈希、ROOT、两场范围、误差图；α_eff 无协方差，原装宏观高场 FORMAT 错误由已验证局部变体处理 |
| 2A.2 连续输运、四统计面、谱系和区域电离 | VERIFIED（所定义观察） | 固定种子旧值与端点逐字段精确，实际四面与单电子/μ 子结果；无法解析单步内往返、不提供直接父 ID |
| 2A.2 真实材料身份及精确撞网 | PARTIAL | 几何与状态 inferred；不能冒充材料 ID。 |
| 2A.3 参考点、三实际供电与一维扫描 | VERIFIED（运行及统计定义）；PARTIAL（物理大样本） | 160 个参考初级+96 个扫描初级；漂移均值对称筛查约 2.16 SEM 待扩大样本；未达到 1000–10000/面 |
| 2A.4 几何审查 | VERIFIED | 参考同层网丝、等效 Ge/PCB、实际外部目录和网格来源 |
| 2A.4 细网格收敛、真实网丝/PCB 与 2/3.5 mm 正式 FEM | BLOCKED | 缺实际参数及匹配/细化的 FEM；2、3.5 mm 仅独立 HEED study |
| 2B 独立 μ 子初级电离与 A/B 联合 | VERIFIED | 41000 实际径迹研究，实际零电离、密度/路径/角度/最近距离/间距、ROOT 及 256 条固定种子逐字段精确复现 |
| 2B 局域能量沉积 | PARTIAL | 真实 API 的 energy_transfer，非逃逸可校正的局域沉积；导电电子能量/方向占位并注明 |
| 2C 完整 μ 子事件数据流与独立雪崩共用 | VERIFIED（软件、小规模实测） | 三场选定 8857 完整运行、无筛选首事件三场前缀验证、B-only 3 条全部完成、全部端点复算、ROOT 回读；长批次部分未完成 |
| 2C 原生/共同集合、时间重心及协方差 | VERIFIED（定义和小样本） | 单侧缺值及零信号测试、实际 B 3 条协方差闭合，原始数据可独立复算 |
| 2C 无偏本征性能、足量 A/B/AB 时间统计 | PARTIAL | 三场共同无筛选 n=1，另一共同事件 8857 成本选择；不得据此给出实验分辨率/增益标定结论 |
| ROOT 原始数据/汇总、图表/回读 | VERIFIED | 分层若干 TTree/TObjString；全计数与抽样字段回读，来源哈希；Phase 0/1 保留全字段精确回归 |
| 权重场/动态 Ge/诱导电流/PCB 实际共同读出/APV25 | DEFERRED | 不在当前阶段 |

Phase 3 前置：
1. 先获取真实 Mesh 织法、加工后 Ge–mesh 间隙、PCB/Pad/接地、Ge 方阻/层厚及至少两套同几何 ANSYS 细化场图；完成收敛及独立直接解/物理量对照。
2. 单电子参考按成本批量扩大样本至 1000–10000/面，单独针对 pre 时间 A/B 差异做独立种子/镜像初始位置筛查。高增益检查空间电荷/雪崩耦合适用性，不随意限制倍增数。
3. 保持共同冻结 HEED 事件源，增加未经输运结果筛选的 μ 子事件数；共同有效集、效率、协方差及数据分量完整。先验证本征时间，不急于电子学结论。
4. 再建立实际 Pad A/B 接线的权重电势/场并验证边界；引入电子、离子 Shockley–Ramo 感应、动态 Ge 电荷扩散/屏蔽及真实 APV25 响应、噪声和阈值/CFD，最终与实验同口径比较。

## 11. 最终 checkpoint 回归与源码清单

`results/07_verification/phase2/phase2_muon_checkpoint_repro_B_8857` 用最终源码、同一源/种子、实际 B-only 760 V/3500 V/cm 重跑，实际 C++ 121.519 s（不同 CPU 并发；不作为物理结果变化）。保存 `timeout_s=900`、`raw_arrivals_requested=true`。结果与旧 smoke B 的 10 个初级记录（含关闭侧）、35626 个端点、2 条 event-side 及 1 条 paired event 四个 CSV 文件 SHA-256 完全一致；ROOT 全数量及抽样值回读继续通过，见 `checkpoint_regression.json`。故逐源电子 flush 的持久化改善未改变固定种子数据。后续可分 batch，独立验证前缀，不擅自截断雪崩。

`results/07_verification/phase2/phase2_final_validation_retry_20261204` 保存最终完整构建及测试日志与源码/场图清单。首次终端 wrapper 使用 set -u 遇到原 Garfield setup 脚本 LD_LIBRARY_PATH 未定义而退出，非项目编译或物理失败；使用已有项目式 set -eo pipefail 重试，不改变安装或 Conda 环境。

最终 CMake Release 编译全部 target（check_field、single_electron、heed_track、gas_transport、primary_heed、muon_response、test_transport）成功，CTest 1/1、Python unittest 24/24、回归工具 self-test 2/2、所有新增 Python 文件语法检查及 git diff --check 通过。编译仍提示原 check_field 的聚合初始化成员及新 PlaneObservation 两个 Crossing 成员省略显式 initializer（均依类型默认初始化为未到达/NaN，已由轨迹单元测试和真实完整物理回归验证）；无编译错误。最终源码/配置/文档、构建二进制和九个原始 ANSYS 输入的 SHA-256 记录于 `results/07_verification/phase2/phase2_final_validation_retry_20261204/source_manifest.json`。
