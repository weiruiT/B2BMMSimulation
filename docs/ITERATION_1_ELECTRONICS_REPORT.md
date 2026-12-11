# Iteration 1 · Collection-only proxy 与 APV25 理想电子学验收

## 数据与事例选择

使用 2026-12-10 09:38:17（北京时间）的 [生产 manifest 快照](../results/07_verification/iteration1_baseline_20261210/campaign_snapshot.json)。生产任务仍可更新原 manifest。每次分析只使用读取到的一个版本，重跑本报告使用快照。

- 入射条件为 π⁻、350 MeV/c、相对 −z 正入射。A 面在 +z，B 面在 −z。参考场图为 3 mm/面、0.1 mm 放大间隙、2 mm PCB、325 目同高度正交圆柱丝网、0.023 mm 丝径和理想接地阳极。活动面 Mesh 为 −760 V，漂移场强为 3500 V/cm。关闭面接地。
- 气体为 Ar/CO₂/CF₄ = 45/15/40，293.15 K、760 Torr。Penning 转移关闭。冻结 HEED 源及气体表按 SHA-256 校验。微观输运基础种子为 `2026120521`，按事例、侧、簇和初级电子派生。冻结源、气体表、原场图及物理源码标识保存在 Metadata。
- event ID 在同一冻结 HEED 源内标识共同入射径迹。每个 ID 可分别具有实际 A-only、B-only、AB 电场的运行。对同一 ID 的完成工况逐初级电子比对种子标识。AB 的 A/B 两路来自同一个 AB 运行。单侧供电与 AB 投影始终保留不同的 scope。
- manifest 接受了 A/B/AB 各 374/376/370 条，加上三次独立保存的 event 0，共有 A-only 375 条、B-only 377 条、AB 371 条。三种供电的交集为 **371 条共同完整事例**。事例列表从实际运行和 manifest 动态计算。
- 已尝试 0–378 共 379 条，其中 302、344、346、362、375、376、377、378 缺部分完成工况。快照中 6 个缺失任务最近一次为 `failed`，8 个标为 `running`。在全计划 0–1999 范围中，1621 个 event 的三种工况均未启动。缺失工况单独记录，完整供电工况的零收集事例保留在该 scope 的效率分母内。

## 模型与时间口径

`CollectedArrivals.t_ns` 为原生雪崩电子路径的终点时刻，源头是共享的 HEED 事例时钟。阳极筛选沿用 Phase 2 的状态 −5 和距对应阳极小于 2 μm 的判据。每条记录的 `cluster,electron` 标识冻结源初级电子，`endpoint` 是这次雪崩中的轨迹索引。现有实现以索引 0 记录原初电子，其余轨迹归入同一次雪崩的后代。数据没有后代逐代父子边。收集电荷同时计入满足阳极判据的原初与后代端点。库计数 `ne` 单独保留。

- `COLLECTION_ONLY_PROXY` 把每次电子收集表示为 −e 的冲激，$e=1.602176634\times10^{-4}$ fC。每 bin 的 $Q_k=-eN_k$，$I_k=Q_k/\Delta t$ 以 fC/ns 计。波形时间轴以 bin 中心记时，半开区间交界分配到右 bin。每个事例核对电荷守恒及端点计数。
- `APV25_NOMINAL_CR_RC` 采用因果响应 $h(t)=(t/\tau)\exp(1-t/\tau)\Theta(t)$。峰值增益设定为 1 归一化幅度单位/fC。默认极性使负收集电荷产生正脉冲。卷积直接使用每 bin 的电荷，公式为离散和 $\sum_j Q_jh(t_n-t_j)$，并按所选极性定号。主运行同时扫描 10、25、50、100 ns。50 ns 和 40 MHz 分别是 APV25 的标称 CR-RC 峰化时间和采样频率。 [French 等，NIM A 466 (2001) 359–365](https://studyres.com/doc/15719269/design-and-results-from-the-apv25--a-deep-sub-micron)
- 连续网格为 −50 至 800 ns，步长 0.25 ns。理想无噪声采样采用 25 ns、16 点，以 HEED $t=0$ 为参考，固定延迟 −50 ns、固定相位 0 ns，首末样点为 −50 和 325 ns。支持固定相位、同一 event 的可复现均匀随机相位与等间隔相位扫描。采样点数、延迟和相位均为理想测试设定。
- AB 共同读出先逐点叠加 AB 上电时 A/B 的输入电荷及其成形波形，再对求和波形做 CFD 与模板拟合。CFD 默认取定向主峰幅度的 20%，选择峰值前第一个有效上升沿过阈点并线性插值。拟合 $P+A h(t-t_0)$，自由拟合常数基线 $P$ 与正向幅度 $A$，对起点 $t_0$ 做 1 ns 粗搜索和局部细化。保存拟合状态及残差 RMS / 采样幅度极差。`fit_t0_ns` 是单冲激模板起点，`cfd_ns` 是成形波形的过阈时刻。
- Phase 2 首达取最早的阳极电子终点时刻，收集电荷重心是等电荷到达时刻的均值。AB 联合重心按实际收集数加权，即使只有一侧响应也有定义。两面首达及两面重心的最小值、算术平均只在 AB 两面都有收集时定义。它们是本征对照量。
- 无有效时间在 ROOT/CSV 中以 NaN 表示，JSON 空统计用 null。零收集、无上升沿、波形窗口截断、采样不足和不可辨识拟合用状态字段记录。效率以该 scope 的完整事例数或三工况共同完整数为分母。统计提供各 scope 的原生完整集、共同完整集内每量的各自有效集、各量共同有效集和跨全部成形时间及五个 scope 的共同有效集。相关与差值在同 ID 的成对有效子集计算。

## 主批次结果

逐个验收了 **1,123 个生产输入 ROOT 文件**，读取 **260,465,778 条收集端点记录**。该数量按实际供电工况累加，包含同一冻结入射事例在不同电场运行中的记录。主 ROOT 含 **7,460 行波形和 7,460 行定时**，逐行回读了全部定时字段，对全部电荷、成形和采样数组分支重新计算哈希并匹配写入值。典型波形选事件 **127**，按共同事例 AB 联合收集数排序取中间条目。

默认无噪声 16 点采样下，371 条共同事例在五个 scope 和四个成形时间全部有收集、有效 CFD 和有效模板时间。每组效率为 371/371，Wilson 95% 区间为 [98.98%, 100%]。原生完整集分别为 375、377、371、371、371 条，各自也均有有效时间。共同样本在这一配置下同时是五个 scope、四个成形时间的共同有效集合。

同一侧的实际单面供电与 AB 上电投影在共同事例上的收集数、电荷、首达、重心及两个重建时间逐值一致。这一比较适用于保存的理想接地阳极静电场和相同的微观种子。 [交付复核](../results/07_verification/iteration1_baseline_20261210/delivery_audit.json)

这批共同事例含 20,108 个冻结源初级电子，已尝试的 379 条合计 21,583 个。8 条未共同完成事例占已尝试事例的 2.11%，包含 6.83% 的初级电子，平均每条 184.4 个，对应共同集合的 54.2 个。完成选择与初级多重性有关，表中不确定度只反映已完成样本的抽样误差。

### 50 ns 标称成形

表中时间均为 ns，均值误差为事件间标准误，标准差使用样本定义。全部条目共享 371 个 event ID。 [完整统计与 bootstrap 区间][timing-summary]

| AB 联合及本征对照量 | 均值 ± SEM | 标准差 | 中位数 | q16–q84 |
| --- | ---: | ---: | ---: | ---: |
| 联合首达（与两侧首达最小值相同） | 2.018 ± 0.070 | 1.345 | 1.615 | 0.855–3.214 |
| 两侧首达算术平均 | 3.488 ± 0.101 | 1.951 | 3.069 | 1.646–5.385 |
| 联合收集电荷重心 | 15.529 ± 0.178 | 3.420 | 15.660 | 12.435–18.699 |
| 两侧电荷重心最小值 | 13.197 ± 0.186 | 3.590 | 13.364 | 9.432–16.957 |
| 两侧电荷重心算术平均 | 15.635 ± 0.152 | 2.927 | 15.706 | 12.663–18.396 |
| 连续 CFD | 17.606 ± 0.209 | 4.023 | 17.755 | 13.915–21.342 |
| 采样模板起点 | 16.175 ± 0.162 | 3.127 | 16.309 | 13.453–19.105 |

- A-only、B-only 的 CFD 标准差分别为 4.898、4.923 ns，模板起点分别为 3.852、3.909 ns。AB 联合在这两个估计量上都较集中。AB 联合的 CFD 和模板起点标准差 bootstrap 95% 区间分别为 [3.747, 4.300]、[2.879, 3.346] ns。
- AB 联合 CFD 与收集电荷重心的 Pearson $r=0.948$，模板起点为 $r=0.994$。与联合首达的相关系数分别为 0.263 和 0.193。相对联合收集电荷重心，CFD 和模板起点的成对平均偏移分别为 $+2.077\pm0.070$ ns、$+0.646\pm0.024$ ns。首个收集电子给出的 1.345 ns 本征散布，在两个电子学定时观测量上分别为 4.023 和 3.127 ns。两个电子学时间主要跟随电荷在整段到达窗口中的分布。 [时间相关图][correlation-png]

### 10–100 ns 成形扫描

| 峰化时间 (ns) | A-only CFD σ (ns) | B-only CFD σ (ns) | AB CFD σ (ns) | A-only 模板 σ (ns) | B-only 模板 σ (ns) | AB 模板 σ (ns) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 5.149 | 5.451 | 4.147 | 3.366 | 3.353 | 2.584 |
| 25 | 4.944 | 5.114 | 4.095 | 3.684 | 3.745 | 2.987 |
| 50 | 4.898 | 4.923 | 4.023 | 3.852 | 3.909 | 3.127 |
| 100 | 4.608 | 4.697 | 3.859 | 3.974 | 4.045 | 3.236 |

在固定 0 ns 相位下，AB 联合 CFD 的均值从 9.751 ns 移到 23.274 ns，散布随成形时间增加略缩小。模板起点均值从 19.756 ns 移到 15.792 ns，散布随峰化时间增加而变宽。10 ns 模板起点在主批次中散布最窄，同时在四事例相位检查中变化最大。扫描表对应一种固定触发与采样设定。 [成形扫描图][tau-png]

### 离散采样拟合曲线上取 20% 和 30% 定时

逐事例求拟合曲线 $P+A h(t-t_0)$ 上升沿达到 $P+fA$ 的时刻。定时幅值以拟合基线 $P$ 为起点，峰值幅度为 $A$。设 $x=(t-t_0)/\tau$，在 $0<x<1$ 解 $x\exp(1-x)=f$，得到 $t_f=t_0+\tau x_f$。固定 $\tau$ 时，同一比例对每个事例加上的时间都一样，均值相应移动，样本标准差与模板起点严格相同。

| 50 ns 成形、25 ns 采样 | 共同有效事例数 | 拟合 t20 均值 (ns) | 拟合 t30 均值 (ns) | t20、t30 的样本标准差 (ns) |
| --- | ---: | ---: | ---: | ---: |
| 实际 A-only | 371 | 20.040 | 22.309 | 3.852 |
| 实际 B-only | 371 | 20.293 | 22.562 | 3.909 |
| AB 同时供电的联合波形 | 371 | 20.159 | 22.429 | 3.127 |

标称成形时，t20 和 t30 分别比每条拟合曲线的起点晚 3.984 ns 和 6.253 ns。AB 联合的两个拟合定时点共享 [2.879, 3.346] ns 的事件 bootstrap 95% 区间。直接在完整成形波形上取 20% CFD 时，AB 联合标准差为 4.023 ns。两个提取流程使用的曲线不同，拟合流程将采样后的多电子收集波形约束为单冲激 CR-RC 模板。实验拟合中若有逐事例变化的上升沿形状参数，恒比位移也会逐事例变化。

用原 ROOT 中 7,460 条拟合逐行复核 14,920 个阈值交点，两个比例在五个 scope、四个成形时间的标准差与各自的模板起点差均小于 $10^{-12}$ ns。运行 [`analysis/fitted_curve_cfd.py`](../analysis/fitted_curve_cfd.py) 时，以主批次目录为 `--input`，指定新的 `--output`，可复算不同 `--fractions`。 [逐事例定时 CSV](../results/05_muon_response/psi_pi_minus_fitted_curve_cfd_20261210/fitted_curve_times.csv) · [完整统计](../results/05_muon_response/psi_pi_minus_fitted_curve_cfd_20261210/fitted_curve_summary.json) · [ROOT 复核](../results/05_muon_response/psi_pi_minus_fitted_curve_cfd_20261210/verification.json)

## 数值与软件验收

| 验收项 | 状态 | 本轮实际证据 |
| --- | --- | --- |
| 固定种子单电子及 HEED 历史回归 | VERIFIED | 新建两个小样本验证 run。旧字段零容差通过。单电子 A/B 各 8 次注入、16034 个端点，HEED 为 1 条 μ 子、21 簇和 29 个初级电子。检查旧 CSV、ROOT 数值、场探针和场图哈希。 |
| 源码、配置、原始场图完整性 | VERIFIED | 修改前记录工作树和 SHA-256，逐项校验原文件及 ANSYS 输入字节。ROOT 和 PyROOT 6.38.04、现有 `hep_env` 与 Garfield++ 安装由现有运行脚本探测。 |
| 收集电荷守恒 | VERIFIED | 合成 bin 边缘测试和主批次所有波形输入检查。收集汇总、读入的 ROOT 端点个数及分面分事例计数一致。 |
| 单冲激、峰化与 CFD 上升沿 | VERIFIED | 测试解析 CR-RC、因果性、两种极性、四个峰化时间、多个过阈以及窗口截断。 |
| 多脉冲线性与 A/B 联合响应 | VERIFIED | 软件测试对照电流和电荷两种卷积形式。主批次对每个 AB 事例及每个 `tau` 验证逐点叠加与直接联合成形一致。 |
| 单侧无信号、全部零收集、重建失败分母 | VERIFIED | 合成测试执行无信号和单侧失效情况，验证联合波形、NaN、失败状态和效率分母。 |
| 卷积时间步长收敛 | VERIFIED | 合成解析解测试，以及实际 event 0–3 四种成形时间的独立精确端点和式对照。 |
| 理想采样与模板拟合 | VERIFIED | 无噪声单冲激覆盖四种成形时间、三组采样周期/点数/延迟、三种相位和三个幅度（108 组），$t_0$ 误差在 0.00002 ns 内。另检查负极性、基线、采样点不足、随机相位复现和响应表适配。 |
| 真实小样本相位扫描 | VERIFIED | event 0–3 四个相位（0、6.25、12.5、18.75 ns）和四个 `tau`。320 条波形和定时行通过 ROOT 回读。 |
| 完整实际批次及 ROOT 回读 | VERIFIED | 见主批次结果与 ROOT 索引。 |
| 实验标定 | DEFERRED | 本轮为收集端点与理想电子学模型验收。 |

实际 event 0–3 的时间步长检查用未分 bin 的原始收集时刻构造 CR-RC 精确和式，在 0.0625 ns 的细网格求参考 CFD。四个事例与四个 `tau` 的比较如下。 [逐事例误差](../results/07_verification/iteration1_baseline_20261210/actual_timestep_convergence.json)

| 时间步长 (ns) | CFD 误差 RMS (ns) | CFD 最大绝对误差 (ns) | 波形最大绝对误差 / 参考峰值 |
| ---: | ---: | ---: | ---: |
| 0.5000 | 0.03343 | 0.07556 | 1.159% |
| 0.2500 | 0.01369 | 0.04183 | 0.218% |
| 0.1250 | 0.00195 | 0.00624 | 0.0540% |
| 0.0625 | 0.00018 | 0.00035 | 0.0081% |

实际相位扫描中，AB 联合模板 $t_0$ 在四个相位间的事例内极差随 `tau` 变化。10、25、50、100 ns 对应四事例极差范围分别为 2.13–13.28、0.63–6.35、0.42–2.62、0.26–1.70 ns。真实模拟端点的多脉冲叠加偏离单冲激模板，固定相位即使给出数值拟合成功，拟合起点仍可随相位变化。这四条仅用于检查采样敏感性。 [相位扫描时间行](../results/07_verification/iteration1_actual_smoke_20261210/timing.csv)

Python 单元测试 46/46，回归工具自测 2/2 通过。小样本回归的 μ 子及单电子运行只用于确认旧程序行为。主批次 π⁻ 波形完全来自既有生产 ROOT。 [验收日志目录](../results/07_verification/iteration1_baseline_20261210/)

## 交付文件与运行命令

| 文件 | 内容 |
| --- | --- |
| [`analysis/electronics_response.py`](../analysis/electronics_response.py) | 独立的分 bin、卷积、采样、CFD 和模板函数 |
| [`analysis/electronics_campaign_input.py`](../analysis/electronics_campaign_input.py) | 复用 Phase 2 的生产检查规则，流式读取 ROOT 到达时刻 |
| [`analysis/iteration1_electronics.py`](../analysis/iteration1_electronics.py) | 命令行入口、统计、ROOT 输出及回读 |
| [`analysis/electronics_figures.py`](../analysis/electronics_figures.py) | 复用现有 ROOT 绘图接口输出六组图 |
| [`tests/test_electronics_response.py`](../tests/test_electronics_response.py) | 可独立运行的电子学数值和效率测试 |

从 Ubuntu WSL 的项目根目录运行。若已存在同名输出，选用新的输出目录。保存的快照用于复现本报告，读取实时 manifest 则使用届时已接受的运行。

```bash
cd ~/workplace/B2BMM_Simulation
unset LD_LIBRARY_PATH PYTHONPATH ROOTSYS CMAKE_PREFIX_PATH
py="$HOME/miniforge3/envs/hep_env/bin/python"
verify=results/07_verification/iteration1_baseline_20261210
mode0=(results/05_muon_response/psi_pi_minus_event0_{A,B,AB}_20261205)

"$py" analysis/iteration1_electronics.py \
  --campaign "$verify/campaign_snapshot.json" --runs "${mode0[@]}" \
  --output results/05_muon_response/psi_pi_minus_collection_only_proxy_apv25_ideal_20261210

"$py" -m unittest discover -s tests -v
"$py" tests/regression.py --self-test
```

实际相位扫描使用 `--through-event 3 --event-id 0 --phase-mode scan --phase-points 4 --bootstrap-reps 0` 指定另一输出目录。主批次示例图可用 `--event-id ID` 选择共同完整事例。可用 `--window START STOP --dt-ns DT --tau-ns 10 25 50 100` 配置成形，用 `--period-ns --sample-points --trigger-ns --trigger-delay-ns` 配置采样。配置 `--response tabulated --response-csv FILE` 可读入因果延迟表 `delay_ns,response`，以该表的主峰归一化。

本轮固定种子检查的回读命令如下。验证运行本身的电压、源种子、输入哈希和软件环境分别保存在各自的 `run_parameters.json` 与 `environment.json` 中。

```bash
legacy=results/07_verification/phase0/phase0_before_20261203_1796289731
"$py" tests/regression.py \
  --single-before "${legacy}_single" \
  --single-after results/03_single_electron/iteration1_before_single_20261210 \
  --heed-before "${legacy}_heed" \
  --heed-after results/05_muon_response/iteration1_before_heed_20261210
```

### ROOT 和图像索引

主批次 [electronics.root][electronics-root] 包含 `Metadata`、`ElectronicsWaveforms`、`TimingReconstruction`。每个波形行以 `event,scope,tau_ns,phase_index` 唯一定位。连续时间轴从 Metadata 重建，采样时刻逐行存储，输入电流可由 `charge_fC / step_ns` 重建。[逐事例时间 CSV][timing-csv]、[统计和 ID 子集][timing-summary]、[队列覆盖和来源][metadata]、[ROOT 回读证据][readback] 可独立检查。六组图还保存在 [figures.root][figures-root]，PNG 与 SVG 均为同名文件。

| 图 | PNG | SVG |
| --- | --- | --- |
| 理想 CR-RC 响应 | [PNG][impulse-png] | [SVG][impulse-svg] |
| AB 同时上电的 A、B 与联合波形 | [PNG][ab-png] | [SVG][ab-svg] |
| 连续波形、25 ns 样点和拟合模板 | [PNG][sample-png] | [SVG][sample-svg] |
| 单侧与双侧电子学时间分布 | [PNG][timing-png] | [SVG][timing-svg] |
| Phase 2 本征与电子学时间相关性 | [PNG][correlation-png] | [SVG][correlation-svg] |
| 成形时间、条件散布及重建效率 | [PNG][tau-png] | [SVG][tau-svg] |

## 物理边界与实验参数

结果描述 **Collection-only proxy 条件下的理想电子学时间性能**。收集代理只使用阳极电子终点，缺少电子漂移及正离子运动的感应电流。理想共同读出使用零时差、单位比例线性相加。真实探测器比较还需要 Ge 电阻响应、PCB Pad 电容与耦合、权重场、前端电荷增益和 ADC 标定、实测脉冲及输入电容、触发延迟与相位分布、样点数与读出模式、pedestal/噪声/饱和及实验定时参考。本轮未执行实验验证。Iteration 2 与 Iteration 3 状态为 DEFERRED。

[electronics-root]: ../results/05_muon_response/psi_pi_minus_collection_only_proxy_apv25_ideal_20261210/electronics.root
[timing-csv]: ../results/05_muon_response/psi_pi_minus_collection_only_proxy_apv25_ideal_20261210/timing.csv
[timing-summary]: ../results/05_muon_response/psi_pi_minus_collection_only_proxy_apv25_ideal_20261210/timing_summary.json
[metadata]: ../results/05_muon_response/psi_pi_minus_collection_only_proxy_apv25_ideal_20261210/metadata.json
[readback]: ../results/05_muon_response/psi_pi_minus_collection_only_proxy_apv25_ideal_20261210/root_readback.json
[figures-root]: ../results/05_muon_response/psi_pi_minus_collection_only_proxy_apv25_ideal_20261210/figures/figures.root
[impulse-png]: ../results/05_muon_response/psi_pi_minus_collection_only_proxy_apv25_ideal_20261210/figures/crrc_response.png
[impulse-svg]: ../results/05_muon_response/psi_pi_minus_collection_only_proxy_apv25_ideal_20261210/figures/crrc_response.svg
[ab-png]: ../results/05_muon_response/psi_pi_minus_collection_only_proxy_apv25_ideal_20261210/figures/ab_waveform_superposition.png
[ab-svg]: ../results/05_muon_response/psi_pi_minus_collection_only_proxy_apv25_ideal_20261210/figures/ab_waveform_superposition.svg
[sample-png]: ../results/05_muon_response/psi_pi_minus_collection_only_proxy_apv25_ideal_20261210/figures/ideal_sampling.png
[sample-svg]: ../results/05_muon_response/psi_pi_minus_collection_only_proxy_apv25_ideal_20261210/figures/ideal_sampling.svg
[timing-png]: ../results/05_muon_response/psi_pi_minus_collection_only_proxy_apv25_ideal_20261210/figures/single_and_joint_timing.png
[timing-svg]: ../results/05_muon_response/psi_pi_minus_collection_only_proxy_apv25_ideal_20261210/figures/single_and_joint_timing.svg
[correlation-png]: ../results/05_muon_response/psi_pi_minus_collection_only_proxy_apv25_ideal_20261210/figures/intrinsic_electronics_correlations.png
[correlation-svg]: ../results/05_muon_response/psi_pi_minus_collection_only_proxy_apv25_ideal_20261210/figures/intrinsic_electronics_correlations.svg
[tau-png]: ../results/05_muon_response/psi_pi_minus_collection_only_proxy_apv25_ideal_20261210/figures/shaping_time_comparison.png
[tau-svg]: ../results/05_muon_response/psi_pi_minus_collection_only_proxy_apv25_ideal_20261210/figures/shaping_time_comparison.svg
