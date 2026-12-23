# Iteration 3 · 理想阳极权重势、感应信号与定时

## 工作范围

本轮在 reference 3 mm 几何上开展理想整面等势阳极感应。实施期间原 reference π⁻ 生产仍在运行，因此本轮源码位于独立副本。原工作树、历史结果和生产 manifest 保留在原处。已现场检查原源码与场图 SHA-256，并验证接入补丁可应用。本轮只启动验收小样本。H32 当前受近网周期接缝场验收约束。 [独立源码][checkout] · [接入补丁][patch] · [Iteration 2 报告](ITERATION_2_H32_REPORT.md)

| 物理模型 | 状态与意义 |
| --- | --- |
| `COLLECTION_ONLY_PROXY` | **VERIFIED**。收集到阳极的电子在端点时刻计入负电荷。 |
| `IDEAL_ANODE_ELECTRON_SIGNAL` | **VERIFIED**。对同一次微观雪崩的原生连续电子路径计算理想阳极 Shockley–Ramo 电流。 |
| `IDEAL_ANODE_ELECTRON_ION_SIGNAL` | **BLOCKED**。具备正离子出生点、漂移和分量输出接口，实际混合气体的正离子输运输入尚无可靠依据。 |
| 动态 Ge、分立 Pad、耦合与实测 APV25 | **DEFERRED**。 |

## 权重电势的构造与验证

现场读取的 ANSYS 模型包含完整的两张接地阳极面，PCB 为均匀 MAT2，$\epsilon_r=4.2$。核对 APDL 电压约束及网格拓扑，未发现内部独立电极。两个气体与 PCB 界面分别由 86 个共边界三角形覆盖整张横向镜像单胞面积。A、B AMP 基底在目标侧的 Mesh 和阴极取 −1 V，在两面阳极及另一侧电极取 0 V。PCB 和另一侧气体的 AMP 节点均为 0 V。

A 面把 $\Phi_{\mathrm{AMP,A}}/(1\,\mathrm V)$ 加上连续函数 $f_A(z)$。$f_A$ 在 A 侧气体为 1，在 B 侧气体为 0，在两个阳极之间随 z 线性变化。B 面使用 $1-f_A(z)$。这个修正使每个气体区只加常数，PCB 内的修正满足均匀介质的 Laplace 方程。配合实际电极边界，符合相同静电边值问题的唯一性。AB 联合权重势等于两面相加。

在原 328,160 个节点 ID 上写出 A、B、AB 三个独立的 `PHI_WEIGHTING_*.lis`，回读后核验编号、记录数和文件哈希。源 AMP 保留原状。目标阳极节点为 1，其他独立电极为 0，节点边界最大误差 0。Garfield++ 用同一参考 `ComponentAnsys123` 网格和 X/Y 镜像周期加载三张势图，并以 AMP 基底做运行时数值对照。

| 原生插值检查 | 最大误差 |
| --- | ---: |
| 288 点本侧 $1+\Phi_{\mathrm{AMP}}$、异侧零权重势 | $5.62\times10^{-16}$ |
| 对应气体/网孔权重场与 AMP 梯度关系 | $4.66\times10^{-9}$ cm⁻¹ |
| X/Y 镜像与等价整周期平移 | 势 $3.97\times10^{-13}$，场 $1.41\times10^{-9}$ cm⁻¹ |
| A+B 叠加与独立加载的 AB 插值 | 势与场差均为 0 |

板内线性权重势与体区工作电场也各自通过运行时检查。`DIRECT_CHECK.lis` 用于原工作场的静电线性叠加验收。迭代 3 的权重势验证来自边界、网格、代数构造和 Garfield++ 插值，独立权重势直接解缺失。 [节点和材料核验][weights] · [Garfield++ 插值核验][weight-runtime]

## Garfield++ 信号与解析验收

`ComponentAnsys123::SetWeightingPotential` 后以 `Sensor::AddElectrode` 注册 A、B、AB，再设置时间窗。微观电子追踪用 `AvalancheMicroscopic::EnableSignalCalculation` 及原生权重势算法。每条连续轨迹由 Garfield++ 分 bin 累积 $q\,[\phi_w(\mathrm{end})-\phi_w(\mathrm{start})]$。感应电流符号为 $i=-q\,\mathbf v\cdot\mathbf E_w$。电子和正离子分别由 `GetElectronSignal` 和 `GetIonSignal` 读取。两项可用时，逐 bin 核对 `GetSignal` 与分量之和。

检查了本机 `Sensor.cc` 的 `m_nEvents` 语义。读取接口用事件数和 bin 宽度归一，故在完整事例边界 `ClearSignal` 后只调用一次 `NewSignal`，同一 π⁻ 事例下全部初级电子与雪崩贡献直接求和。对收集代理使用 Iteration 1 的 $e=1.602176634\times10^{-4}$ fC，对原生 Ramo 信号用该版本 Garfield++ 的 $1.602176487\times10^{-4}$ fC。

平行板测试采用 $\phi_w=1-z/d$，从 $z=0.4d$ 出发。电子、正离子、成对积分分别为 $-0.4e$、$-0.6e$、$-e$。两对粒子在同一 Sensor 事例中得到 $-2e$，再调用一次 `NewSignal` 后读数变为 $-e$，复现原生平均语义。测试的四个 bin 宽度为 0.1、0.25、0.5、1 ns，解析电流单 bin 最大差 $2.26\times10^{-18}$ fC/ns。另用纯 Ar 正离子迁移率和真实 `AvalancheMC::DriftIon` 到达 0.01 cm 阴极，时间约 3654 ns，积分 $-9.61306\times10^{-5}$ fC，与端点公式一致。含输入加载的整套平行板用例实测约 0.09 s，这项纯 Ar 试验只提供离子接口成本基准。 [平行板台账][plate] · [原生纯 Ar 离子检查][native-ion] · [平行板耗时][plate-cost]

混合气侧采用 Ar/CO₂/CF₄ = 45/15/40、293.15 K、760 Torr。本地纯气表与公开的 Ar–CO₂、Ar–CF₄ 等数据无法建立本配方正离子迁移率的依据。待补参数为适用离子种类或有效混合气离子组分、相应 $E/N$ 区间的正离子迁移率及扩散模型。按名义电场估算，漂移区约 14 Td，放大区约 304 Td，近网范围以实际场图为准。正离子接口的物理范围为雪崩电离。它按单次电离点逐个漂移并核对 `ni`，如开启则使用不同的随机数流和足够长的时间窗。当前 B2B 的 $I_{\mathrm{ion}}$、$I_{\mathrm{total}}$ 用 NaN 表示不可用。 [Ar–CO₂ 迁移率测量](https://arxiv.org/abs/1804.10288) · [CF₄ 与 Ar–CF₄ 迁移率测量](https://cds.cern.ch/record/2643954/files/pdf.pdf#page=2)

固定种子 reference A/B 各 8 次注入的信号开关对照通过。43 列旧事件字段、16,034 个原生电子端点、ROOT 数值和静电场哈希均零容差一致。新鲜单电子和 HEED 基准也通过历史回归。首次单电子试跑因重复绑定 Garfield++ 的随机数引擎副本而重置了碰撞序列，修正后以上述新运行复验。 [信号开关回归][signal-regression] · [旧基准回归][legacy-regression]

为减少权重势查询，提供可选的 `B2B_SIGNAL_ENGINE=binned`。同一时间 bin 内的 $q\Delta\phi$ 望远镜求和只需要首尾状态，跨 bin 的每段保留原生两端并调用同一 Sensor 权重势核。微观路径、跨 bin 插值和电荷数保持原来的定义。对照 16 次注入、每次 3 电极 × 3401 bin，原生与缩并后的最大电流差为 $7.69\times10^{-15}$ fC/ns，端点仍零容差相同。相同 16 次注入的元数据生成到运行完成耗时分别约 120 s（关信号）、406 s（原生信号）、128 s（缩并）。这些是现场壁钟时间，受并行负载影响。 [缩并电流比对][binned] · [缩并端点回归][binned-regression]

## 同事例原始信号与理想电子学

原始时间轴采用 −50 至 800 ns 的 bin 中心，步长 0.25 ns。每 bin 的感应电荷等于 Garfield++ 平均电流乘以 bin 宽度，再用 Iteration 1 的归一化 CR-RC 核做电荷卷积。默认峰化 50 ns，25 ns 采样，16 点，首样点 −50 ns，固定零相位和无噪声。分别计算原始峰值绝对电流、积分电荷、绝对积分电荷 10–90% 时间宽度、成形峰值、连续 20% CFD、模板拟合起点与拟合曲线的 20%/30% 上升沿定时。均值和散布在同一批完整事例内比较。零信号及拟合失败保留，效率分母使用完整事件数。

### Reference 单电子检查

开关回归样本的工作条件为 A 面 650 V／3500 V/cm、B 面 700 V／1000 V/cm 的原 reference 基准。从两面各 8 次中漂移区注入得到以下软件和物理筛查。定时差在两种模型均有效的同一组事例上取电子感应减收集代理。

| 面 | 拟合 t20 同时有效 | t20 样本标准差，代理→电子 (ns) | 平均成对 t20 差 (ns) | 平均积分，代理→电子 (fC，全 8 次) |
| --- | ---: | ---: | ---: | ---: |
| A | 7 | 0.190→0.179 | −0.0718 | −0.08772→−0.01201 |
| B | 6 | 0.933→0.940 | −0.0599 | −0.22234→−0.02602 |

代理 t20 有效数为 A 7/8、B 6/8，电子感应在两面各为 8/8。零阳极收集的 3 次注入也有弱感应电流，无噪声拟合能返回定时。这种有效率取决于当前理想数值判据，实验效率还依赖触发、噪声和阈值。 [完整单电子统计][single-summary]

### Reference π⁻ 完整粒子事例

同一份冻结 HEED 源提供 350 MeV/c、正入射的 π⁻。A/B 同时供电，Mesh 各为 −760 V，漂移场设定值均为 3500 V/cm。按历史运行可复现性和较低的初级电子数选取三个先导事例，保留全部 37 个初级电子。各面与联合信号都使用同一次输运，AB 时间从联合成形波形提取。粒子事例 431 的 19 条初级电子输运记录、72,194 条阳极到达记录和 74,115 条雪崩电子端点与历史记录逐字段相同，字段对照排除耗时列。 [粒子固定种子回归][particle-regression]

| 事例 | 初级电子 | 阳极收集电子，A+B | 信号计算方式 | C++ 运行耗时 (s) |
| --- | ---: | ---: | --- | ---: |
| 431 | 19 | 72,194 | 原生 | 1898.5 |
| 1059 | 8 | 59,421 | 按 bin 缩并 | 466.3 |
| 5464 | 10 | 64,486 | 原生 | 1643.2 |

各事例耗时取 `response_settings.json`，包含该事例的微观输运及信号计算，受同期负载和雪崩规模影响。各面及 AB 都有 3/3 条完整事件通过连续 CFD 和采样拟合。三个模型中只有代理和电子感应进入成对统计，两者的原生、共同有效集均为 431、1059 和 5464。

| AB 联合量 | 收集代理平均 | 电子感应平均 | 收集代理样本标准差 | 电子感应样本标准差 |
| --- | ---: | ---: | ---: | ---: |
| 积分电荷 (fC) | −10.473 | −1.044 | 1.031 | 0.103 |
| 原始峰值绝对电流 (fC/ns) | 8.866 | 0.879 | 1.589 | 0.169 |
| 原始绝对电荷 10–90% 宽度 (ns) | 17.811 | 17.813 | 3.785 | 3.771 |
| 成形峰值（归一化幅度） | 10.353 | 1.032 | 1.003 | 0.101 |
| 连续 CFD 20% (ns) | 16.104 | 16.041 | 3.552 | 3.523 |
| 采样拟合上升沿 t20 (ns) | 18.935 | 18.889 | 3.647 | 3.643 |
| 采样拟合上升沿 t30 (ns) | 21.204 | 21.159 | 3.647 | 3.643 |

AB 联合的连续 CFD 平均提前 0.063 ns。拟合 t20 平均提前 0.045 ns，各事例提前 0.038–0.050 ns。A、B 面的平均 t20 分别提前 0.051 和 0.048 ns。固定峰化时间的模板仅平移时，t20 与 t30 相差固定的 2.269 ns，因此各模型内两种恒比取点有相同的样本标准差。电子感应的平均积分及成形幅度约为收集代理的 10%，对应本轮模型所保留的电子路径权重势差。正离子缺项时，幅度比例只适用于这两个模型的比较。

该先导样本有目的地选取，表内散布及自举区间仅描述这三条轨迹。总体 π⁻ 时间分辨、真实实验效率和实际正离子对定时的改变量仍无估计。 [逐事例时间和信号特征][timing-csv] · [原生与成对统计][timing-json]

## 验收与产物

**软件验证 VERIFIED**。Python 单元测试 48/48、CTest 1/1、历史回归工具自检 2/2。真实输入验证包含原生 reference 开关、收集守恒、电子端点权重势差闭合及 A+B=AB 信号叠加。ROOT 回读覆盖 85,025 条原始信号、170,050 条成形波形、800 条采样和 50 条定时记录的计数，逐值对照 50 条定时行，并确认全部原始记录中的离子及总电流为 NaN。五组图均通过 PNG、SVG 和 ROOT TCanvas 回读。 [Python 测试][unit-log] · [CTest][ctest-log] · [回归自检][regression-self] · [ROOT 回读摘要][root-readback]

**物理验证 VERIFIED**。解析平行板、电极边界、工作场、权重势插值与 reference 电子积分闭合验证均已执行。实用正离子迁移率及实验标定状态见模型表。 [Reference 工作场验收][reference-field]

| 图组 | PNG | SVG |
| --- | --- | --- |
| 理想权重电势与权重场 | [PNG][weight-png] | [SVG][weight-svg] |
| 同一次雪崩的电子感应与收集代理 | [PNG][avalanche-png] | [SVG][avalanche-svg] |
| 平行板电子、正离子和积分电荷 | [PNG][plate-png] | [SVG][plate-svg] |
| 同一 π⁻ 事例的成形波形与 25 ns 采样 | [PNG][shape-png] | [SVG][shape-svg] |
| 两种可用模型的连续与采样定时散布 | [PNG][timing-png] | [SVG][timing-svg] |

信号与定时 ROOT 包含 `Metadata`、`RawSignals`、`ElectronicsWaveforms`、`ElectronicsSamples`、`Timing` 和 `TimingSummary`。平行板图显示正离子解析验证，B2B 模型图只绘制有结果的信号。 [信号与定时 ROOT][signals-root] · [五张 ROOT 画布][figures-root] · [图表索引][plot-index]

## 运行与交付

| 源码 | 用途 |
| --- | --- |
| `field/compose_weighting.py` | 边界、材料面、AMP 条件、权重势构造和 SHA-256 核对。 |
| `src/InducedSignal.hh`、`src/muon_response.cc`、`src/single_electron.cc` | 在原连续输运上挂接权重势、Sensor 累积、正离子接口、逐事例电流和积分验收。 |
| `src/signal_validation.cc`、`CMakeLists.txt` | 平行板解析与原生离子接口测试、Garfield++ 原生权重势探针和构建入口。 |
| `scripts/run_induced_signal.sh` | 校验 reference 网格、权重势和输出来源后启动独立信号 run。 |
| `analysis/iteration3_signal.py`、`analysis/induced_signal_figures.py`、`tests/test_induced_signal.py` | 匹配事例对照、复用 Iteration 1 电子学、ROOT、定时与绘图验证。 |

常规电子输运入口的信号开关默认关闭。实际分析使用独立运行编号，当前 reference 的生产 manifest 仍只包含原本的本征输出模型。对未来已校验的混合气正离子数据，`B2B_SIGNAL_ION_MOBILITY` 指向迁移率文件，`B2B_SIGNAL_STOP_NS` 需要覆盖离子到达；出现窗口外端点时程序拒绝发布积分。

现有权重势通过节点和运行时验收后，可在独立副本执行以下命令。示例使用新输出 ID 和冻结的 π⁻ 源。需要正式样本时由用户设定范围及运行预算。

```bash
set -e
project=/home/thoriatong/workplace/B2BMM_Simulation
v="$project/results/07_verification/iteration3_signal_20261210"
cd "$v/checkout"
unset LD_LIBRARY_PATH PYTHONPATH ROOTSYS CMAKE_PREFIX_PATH
export B2B_CONDA_ENV=hep_env GARFIELD_INSTALL="$HOME/garfieldpp/install"
export B2B_WEIGHTING_RUN="$v/weighting"
export B2B_PRIMARY_RUN="$project/results/04_primary_ionisation/psi_pi_minus_ab3_20261205"
export B2B_GAS_RUN="$project/results/02_gas_transport/phase2_gas_1796377170"
export B2B_HV_A=760 B2B_HV_B=760 B2B_ED_A=3500 B2B_ED_B=3500
export B2B_ACTIVE_SIDES=AB B2B_MUON_SEED=2026120521
export B2B_MUON_ARRIVALS=1 B2B_PARTICLE_ENDPOINTS=1
export B2B_SIGNAL_ENGINE=binned
stamp=$(date +%Y%m%d_%H%M%S)
id="reference_ideal_anode_$stamp"
B2B_RUN_ID="$id" B2B_MUON_START_EVENT=0 B2B_EVENTS=1 B2B_TIMEOUT=2400 \
  bash scripts/run_induced_signal.sh particle
"$HOME/miniforge3/envs/hep_env/bin/python" analysis/iteration3_signal.py \
  --particle "results/05_muon_response/$id" --weighting "$v/weighting" \
  --plate "$v/plate" --output "results/05_muon_response/${id}_analysis"
```

[checkout]: ../results/07_verification/iteration3_signal_20261210/checkout/
[patch]: ../results/07_verification/iteration3_signal_20261210/iteration3_signal.patch
[weights]: ../results/07_verification/iteration3_signal_20261210/weighting/weighting_validation.json
[weight-runtime]: ../results/07_verification/iteration3_signal_20261210/weighting/weighting_runtime.json
[plate]: ../results/07_verification/iteration3_signal_20261210/plate/parallel_plate_checks.csv
[native-ion]: ../results/07_verification/iteration3_signal_20261210/plate/parallel_plate_native_ion.csv
[plate-cost]: ../results/07_verification/iteration3_signal_20261210/plate_cost.log
[signal-regression]: ../results/07_verification/iteration3_signal_20261210/regression_signal_on_off.log
[legacy-regression]: ../results/07_verification/iteration3_signal_20261210/regression_legacy_baselines.log
[binned]: ../results/07_verification/iteration3_signal_20261210/native_binned_comparison.json
[binned-regression]: ../results/07_verification/iteration3_signal_20261210/regression_native_binned.log
[single-summary]: ../results/07_verification/iteration3_signal_20261210/single_timing_summary.json
[particle-regression]: ../results/07_verification/iteration3_signal_20261210/fixed_seed_particle_comparison.json
[timing-csv]: ../results/07_verification/iteration3_signal_20261210/signal_comparison/timing.csv
[timing-json]: ../results/07_verification/iteration3_signal_20261210/signal_comparison/timing_summary.json
[unit-log]: ../results/07_verification/iteration3_signal_20261210/unittest_final.log
[ctest-log]: ../results/07_verification/iteration3_signal_20261210/ctest.log
[regression-self]: ../results/07_verification/iteration3_signal_20261210/regression_self.log
[reference-field]: ../results/07_verification/iteration3_signal_20261210/reference_checks.log
[root-readback]: ../results/07_verification/iteration3_signal_20261210/signal_comparison/root_readback.json
[signals-root]: ../results/07_verification/iteration3_signal_20261210/signal_comparison/signals.root
[figures-root]: ../results/07_verification/iteration3_signal_20261210/signal_comparison/figures/figures.root
[plot-index]: ../results/07_verification/iteration3_signal_20261210/signal_comparison/figures/plot_index.json
[weight-png]: ../results/07_verification/iteration3_signal_20261210/signal_comparison/figures/ideal_weighting.png
[weight-svg]: ../results/07_verification/iteration3_signal_20261210/signal_comparison/figures/ideal_weighting.svg
[avalanche-png]: ../results/07_verification/iteration3_signal_20261210/signal_comparison/figures/single_avalanche_current.png
[avalanche-svg]: ../results/07_verification/iteration3_signal_20261210/signal_comparison/figures/single_avalanche_current.svg
[plate-png]: ../results/07_verification/iteration3_signal_20261210/signal_comparison/figures/electron_ion_and_integral.png
[plate-svg]: ../results/07_verification/iteration3_signal_20261210/signal_comparison/figures/electron_ion_and_integral.svg
[shape-png]: ../results/07_verification/iteration3_signal_20261210/signal_comparison/figures/shaped_model_comparison.png
[shape-svg]: ../results/07_verification/iteration3_signal_20261210/signal_comparison/figures/shaped_model_comparison.svg
[timing-png]: ../results/07_verification/iteration3_signal_20261210/signal_comparison/figures/timing_model_comparison.png
[timing-svg]: ../results/07_verification/iteration3_signal_20261210/signal_comparison/figures/timing_model_comparison.svg
