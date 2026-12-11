# Phase 2 源码阅读指南（面向物理研究者）

## 1. 从运行命令按实际调用顺序读

| 研究问题 | 先读的入口 | 接着读 |
|---|---|---|
| 电场 | `scripts/run_validation.sh` / `scripts/run_common.sh` | `field/B2B_MM_basis.mac` → `field/compose_field.py` → `src/check_field.cc` → `src/Simulation.hh` |
| 气体宏观参数 | `scripts/run_gas_transport.sh` | `analysis/gas_transport.py plan` → `src/gas_transport.cc` → `analysis/gas_transport.py archive` → `analysis/plot_gas_transport.py` |
| 单电子 | `src/single_electron.cc` | `TransportObservables.hh` 的注入方案 → `ElectronTransport.hh` 的一次连续微观雪崩 → `analysis/summarize.py` / `analysis/phase2_single.py` |
| 独立 HEED 初级电离 | `scripts/run_primary_heed.sh` | `src/primary_heed.cc` → `PrimaryIonisation.hh` 有限气体板层 → `analysis/phase2_primary.py` → `analysis/phase2_primary_compare.py` |
| μ 子完整本征响应 | `scripts/run_muon_response.sh` | `phase2_muon.py prepare` → `src/muon_response.cc` → **同一** `ElectronTransport.hh` → `phase2_muon.py analyze` → `phase2_compare_muon.py` |
| 原有 HEED 兼容路径 | `scripts/run_heed_validation.sh` | `src/heed_track.cc` → `analysis/summarize_heed.py`（保留既有基准，不冒充新事件级分析） |

## 2. 物理步骤和需要重点读的变量

**配置/电势。** `config/defaults.env` 经 `config/defaults.py` 校验并生成 C++ 缺省头文件。ANSYS 以 mm 输出；`Geometry` 以 cm 保存。全局 z 从 PCB 中心向 A 面为正，`sign`=+1(A)/−1(B)。`meshVoltage=-HV`；阴极势为 −HV−Ed×driftGap_cm。场图是一套 FEM 节点及材料连接关系，不是独立的一张场强数组；compose 对四基底逐节点线性叠加。载入后 `setupField` 指定气体和周期。真实供电侧由电势设置决定。

**气体。** `setupGas` 对每次运行设定相同组分、T、P，Penning 禁用。宏观 `RunMagboltz` 是匀强场 swarm 平均；电子碰撞表由 `Initialise` 另建。不用宏观速度驱动微观轨迹；宏观速度仅作比较与名义漂移时间。α、η (cm⁻¹) 表示每单位长度平均电离、附着，α_eff=α−η。误差由 Magboltz 输出百分数，α_eff 的协方差未提供。

**HEED。** `DriftSlab` 描述同一条 μ 子直线穿越两个独立气体区。A 入口选定 (x,y,z,t=0)；按同一动量方向和 β 算 B 入口，t=飞行长度/(βc)。`TrackHeed` 分侧生成独立团簇/导电电子（不模拟中间固体散射）。实际使用 HEED δ 电子输运并记录团簇与导电电子各自位置、时间；`energy_transfer_eV` 是 HEED 团簇转移能量，不简单等同实际局部沉积。导电电子能量/方向字段不是 API 提供的 δ 电子初态，转入微观雪崩使用设置的 0.1 eV、各向同性种子。所有 event-side 行保留。气隙覆盖值是 gas-only，不重新标尺 FEM。独立每事件每面的随机子种子记录在表中。

**电子输运。** `ElectronTransport::simulate` 仅调用一次原生 AvalancheElectron；`SetUserHandleStep` 记录 pre-step 点，`SetUserHandleIonisation` 记录电离。关闭会改变本机 RNG 路径的原生 drift-line 储存；`reconstructStepPaths` 按完整种子初态、处理次序与端点核实归属，第一条为原始电子。无明确父 ID，只能确定同一雪崩的后代身份；归属矛盾时抛错，不猜测。`measurePlanes` 用多个 offset(µm)，pre 在网丝外包络向漂移区，post 在内包络向放大区；一次线性夹区求首个正向穿过，可能遗漏单步内往返。每条轨迹计一次；出生在 post 下游的电子不算穿越。初始 pre/post、谱系 crossing 概率、穿网产额不是同一统计量。`ionisationRegion` 按真实包络 z 分 drift/mesh/amp/outside；不是按虚拟面分类。

**全事件聚合。** `muon_response.cc` 遍历冻结的源电子 ID，根据 event/side/cluster/electron ID 派生种子，将每初级电子作为一次独立雪崩（忽略空间电荷、电子/离子相互作用）；不重复生成电离。关闭侧和离开有效板层的电子仍记录。阳极收集由端点 status 和面容差判断（材料失踪仍是 inferred），`collectArrival` 累加收集时间并稳定求总体二阶中心矩。库 ne 不等于 collected。事件级 `aggregate_event` 保留 n_primary=0、无响应等边界；`combine_event` 取有限首达的最小值、按收集电子个数合并均值/方差，不把无值置零。有效增益是平均收集数/初级电子，包括零增益；零初级事件的逐事件增益无定义但计入事件效率。电子电荷幅值 q=1.602176487×10⁻⁴ fC，输出 charge magnitude 非感应电流。

**时间。** 绝对 ns 使用共同 μ 子时钟；最近团簇名义时间 t_creation+d/v_drift 与实际最早电子到达不同。各时间均用原生有效集，另在交集计算；`time_statistics` 建立顺序观测差的协方差矩阵并核验总方差等式，阶段选取可能不同电子，差可为负。RMS 指总体标准差；SEM 用样本标准差/√n，分位数和有效数同步输出。电子端点重心是等权收集电荷时间，不是 APV25 阈值/CFD 时间。

**比较。** `phase2_compare_muon.py` 首先验证相同冻结源、事件、种子、实际电极条件，分 actual A-only、actual B-only、AB 中 A、AB 中 B、AB 联合五种；同一观测量取共同有效事件集合。真正关闭另一面与只分析 AB 的一面不等价。双面无响应时所有时间 NaN。

## 3. 独立复核途径

读取 `run_parameters.json`、`run_status.json`、`environment.json`、配置快照、场图和源哈希；结果仅使用 completed run。分析脚本将 CSV 写入 ROOT 并检查计数、抽样数据及元数据回读。原始 CSV 保留，便于逐事件时间和分母复算。验证优先运行 `tests/regression.py`（固定种子的历史同参数数据精确比对）、CTest 的轨迹及统计面单元测试、Python 的零电离/零收集/单侧缺值/共同集合及协方差测试。实际样本和局限见 Phase 2 报告。


### 关键实现定位（Phase 2 当前版本）

- `field/compose_field.py:138` compose：四基底叠加；`src/Simulation.hh:62,76` setupGas/setupField：气体与 FEM 导入。
- `src/gas_transport.cc:34,92` runMagboltz/main：宏观表；`src/single_electron.cc:45` 旧命令且共享新输运。
- `src/TransportObservables.hh:22,55,114` firstForwardCrossing/reconstructStepPaths/primaryLossType。
- `src/ElectronTransport.hh:37,61,80,115` simulate/ionisationRegion/measurePlanes/collectArrival。
- `src/primary_heed.cc:76` main；`analysis/phase2_primary.py:12` analyze。
- `src/muon_response.cc:25` main；`analysis/phase2_muon.py:28,57,67,84,98,125` prepare/combine_arrivals/aggregate_event/combine_event/time_statistics/analyze。
