# 坐标、电压符号、单位与统计约定

## 1. 单位边界

| 物理量 | ANSYS 导出 | Garfield++ C++ 核心及输出 |
|---|---|---|
| 位置、长度 | mm | cm；`1 mm=0.1 cm`，`1 µm=1e−4 cm` |
| 时间 | 不涉及 | ns；同一事件使用同一绝对 t0 |
| 电势 | V | V |
| 电场 | 通过节点势/坐标求导 | V/cm；名义 Ed 参数也是 V/cm |
| 电子能量 | 不涉及 | eV |
| 气体温度/压力 | 不涉及 | K/Torr |
| 动量 | 不涉及 | eV/c |
| 电量 | 不涉及 | 约定 fC；计数乘电荷，不等同感应电量 |
| 电流 | 不涉及 | 约定 fC/ns；尚未实现信号输出 |

`geometry.txt` 的 9 个值依次为 pitch、gap A/B、drift A/B、PCB thickness、总节点、总单元、wire diameter。节点数和单元数不作长度转换。前六个及最后一个是 mm。导入 `ComponentAnsys123.Initialise(..., "mm")` 让 Garfield++ 转换节点坐标；C++ `Geometry` 只另外换算本模块所用的几何参数，不能把已经是 cm 的场接口或导入坐标再次换算。气体为 ANSYS 材料号 1 → Garfield++ 材料索引 0；材料 2 PCB、3/4 网丝（PERX=10 是边界识别标记而非真实金属介电常数）。

## 2. 全局坐标

z=0 为理想 PCB 中央，A 面朝正 z，B 面朝负 z。`s=+1/-1` 表示 A/B。几何源文件定义 325 目 (`pitch=25.4/325 mm`)、丝径 0.023 mm、PCB 厚度 2 mm、两面气体放大间隙 0.1 mm、漂移间隙 3 mm。网丝位置是同高度圆柱几何的包络，不代表真实交错编织丝网。各面坐标如下（cm）：

| | A | B |
|---|---:|---:|
| 等效阳极 `z_anode` | +0.1000 | −0.1000 |
| 网丝内包络 `z_mesh,inner`（最近阳极） | +0.1100 | −0.1100 |
| 网丝中心 | +0.11115 | −0.11115 |
| 网丝外包络 `z_mesh,outer` | +0.1123 | −0.1123 |
| 阴极 `z_cathode` | +0.4123 | −0.4123 |

网丝内/外包络对应 `z_anode+s*gap` 和 `z_anode+s*(gap+wire)`。局部漂移深度 \(d_{\rm drift,local}=s(z-z_{\rm mesh,outer})\) 从网丝外包络朝该面阴极计正；局部放大距离 \(s(z-z_{\rm anode})\) 从阳极朝网丝计正。注入 x/y 在一个 pitch 上均匀抽样；Garfield++ 采用 X/Y 镜像周期，z 不周期。原始 `mid_drift` 是 1.5 mm 深度，`drift` 阴极内 10 µm，`mesh` 外包络上游 50 µm。不同模式应单独分析。

## 3. 电势与场

阳极理想固定为 0 V，HV 参数是正幅值：

\[
V_{\rm mesh}=-HV,\quad V_{\rm cathode}=V_{\rm mesh}-E_d\,d_{\rm drift,cm}.
\]

名义放大场幅值 \(HV/g_{\rm amp,cm}\)；局部 FEM 电场可含横向分量，不是均匀平行板。默认 A: mesh −650 V、cathode −1700 V、Ed 3500 V/cm、名义放大 65000 V/cm；B: mesh −700 V、cathode −1000 V、Ed 1000 V/cm、名义放大 70000 V/cm。正 HV/Ed 并不表示电子向正 z：A 主导 `Ez>0`，电子向 −z；B 主导 `Ez<0`，电子向 +z。关闭面需在实际电势配置中设定 Mesh/Cathode 电压，不能仅停止该面注入。

## 4. 本机 Garfield++ API 的单位核实

以下为当前安装树 `/home/thoriatong/garfieldpp/install/include/Garfield` 与本地源码 `/home/thoriatong/garfieldpp/Source` 中的接口证据；将来切换版本时应重新核实，不能假设接口恒定：

- `Medium.hh` 的 `ElectronVelocity` 是 cm/ns；`ElectronDiffusion` 的纵横系数是 cm^(1/2)，匀强场漂移长度 d 时 \(\sigma=D\sqrt d\)，不是时间扩散率 cm²/ns；`ElectronTownsend`/`ElectronAttachment` 均 cm⁻¹。
- `FundamentalConstants.hh` 中 `SpeedOfLight = 29.9792458` cm/ns，`ElementaryCharge = 1.602176487e-4` fC（使用安装版常量）。一个电子实际电荷为负；数量乘该常量给电荷幅值。
- `Source/Sensor.cc` 的 `GetSignal` 在未积分、未成形的原始信号时返回 `ElementaryCharge*sig/(m_nEvents*m_tStep)`，即事件平均的 fC/ns；不能再乘一次电子电荷。积分/卷积后的值与单位需根据处理函数重新核实。
- 同源码 `AddInducedCharge` 累计 `q*(w1-w0)`、`GetInducedCharge` 只除以事件数；`AvalancheMicroscopic.cc` 给 `AddInducedCharge` 传入 ±粒子权重（单位电子电荷数），所以此接口若将来输出 fC 需显式乘 `ElementaryCharge`。不能混淆与 `GetSignal` 的单位。当前没有调用这些信号接口，本条是本地源码核实，不是实际信号验证。

## 5. 时间、损失与缺失值

`t0_ns`/`creationTime_ns` 为电子创建时间；端点 `t1_ns` 为该电子的绝对时间。输运耗时应显式计算 `t1_ns−t0_ns`，HEED B 入射具有相对于 A 的几何飞行延迟。`t_first_ns` 为所有阳极收集电子中最早的绝对到达时间，并非某个初始电子本身到达，也不是 APV25 时间。重复穿过统计面只能按第一次有定义的初始电子穿越计数。端点 `StatusLeftDriftMedium=-5` 本身不证明到达阳极；当前还要求距离该面理想阳极小于 2 µm。不同损失类型要有实际状态/路径证据。缺失到达为 `nan`（CSV/ROOT）或 `null`（严格 JSON），不是数值 0。

## 6. Phase 1 统计面及注入模式

虚拟统计面的 `MESH_PLANE_OFFSET_UM=5` 是观察约定。对于 s=±1，`pre = meshOuterZ + s*offset`、`post = meshInnerZ - s*offset`，目前分别为 A/B ±0.1128 cm 与 ±0.1095 cm。两面正向穿越均满足 s(z−z_plane) 从正到非正，统计一次首次夹区，时刻由连续 callback 相邻点线性插值。`*_cross_bracket_ns` 是夹区宽度。`depth` 下注入 `z0 = meshOuterZ + s*f*driftGap`，要求位于 pre-plane 上游且阴极内。`amp_entry` 直接在 post-plane 注入，漂移/透网效率不适用。`mid_drift`、`drift`、`mesh` 保留旧物理注入坐标。

所有一级电子创建时间为 0 ns。`drift_time_ns = pre_mesh_time_ns - creation_time_ns`，`mesh_transit_time_ns = post_mesh_time_ns - pre_mesh_time_ns`，均为初始电子且相应观测必须存在。`first_anode_minus_primary_post_ns` 和 `first_ionization_amp_minus_primary_post_ns` 是事件级最小时间减初始电子首达 post 的**有符号**时间差，子代可能先到。`anode_time_spread_ns` 是单事件收集电子时间的总体 RMS（1 个收集电子为 0，零收集为 NaN）。电荷输出 `collected_electron_charge_magnitude_fC = N_collected*1.602176487e-4` 为收集电子电荷幅值，实际电子符号为负。

## Phase 2 追加约定

- HEED 的共同绝对时钟以 A 外气体入口为 t=0；B 入口根据共享直线与 βc 计算，固体段不生成团簇。θ 为相对 −z 的极角、φ 为 xy 方位角；路径长度为实际板层法向长度/|cosθ|（剔除横边截断的运行），不是统一的全局 z 距离。
- 初级簇及导电电子的各自全局 x,y,z(cm),t(ns)；局部 `mesh_distance_cm` 是距本面网丝**外**包络的正向漂移深度。独立 HEED 气隙覆盖参数 mm 明确转 cm，不改变 FEM。
- `offset_um` 相对于对应网丝外/内包络取正：pre=z_outer+sign*offset×10⁻⁴ cm、post=z_inner−sign*offset×10⁻⁴ cm。
- 事件级本征时间为共同绝对 ns；nominal_elapsed=d/|v_d| 是近似相对耗时，nominal_time=团簇创建时刻+该耗时。无定义 NaN，JSON null。相同事件集合的 RMS/SEM/协方差注明样本统计口径。
- charge 是收集电子数乘项目原有电荷幅值常数 1.602176487×10⁻⁴ fC，不是带符号的真实感应电荷。无真实电流或电子学时间输出。
