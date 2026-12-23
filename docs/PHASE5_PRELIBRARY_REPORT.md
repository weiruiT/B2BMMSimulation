# Phase 5 单电子响应库前置研究 · 2026-12-13

**结论为 PARTIAL，暂不具备正式建库条件。** 可以复用已对账的雪崩电离出生点，独立计算指定离子输运模型下的感应信号。真实三元气体的正离子输运仍为 BLOCKED。当前 FEM 支持把 0.20 mm 作为体区候选边界，但尚未证明上游传播精度、参考面状态相容或下游响应等效。

[事前登记](PHASE5_CRITERIA.md) · [数据定义](data_schema.md#phase-5) · [全部结果](../results/07_verification/phase5_v1/) · [独立实现](../phase5/) · [图片索引](../results/07_verification/phase5_v1/figures/plot_index.json)

|问题|软件状态|物理证据与边界|
|---|---|---|
|历史电离与电子关联|VERIFIED|两条 760 V 单电子历史通过逐行核对，三条 π⁻ 只回放电子。|
|离线三维离子与电荷积分|VERIFIED，限 TEST_ONLY|平板解析 VERIFIED。Reference 仅 7 个不同出生点及 3 条细步长复核，输运参数 BLOCKED。|
|同源联合成形|IMPLEMENTED，解析对照 VERIFIED|真实整条雪崩的离子与联合读出 BLOCKED。全量测试回放未运行。|
|体区场和权重势|VERIFIED，限本次采点|未验证独立网格收敛或高阶场误差。|
|漂移侧首穿越、下游相对电流|VERIFIED，限软件与四条注入|传播、状态和下游分布均 PARTIAL。|
|精确节点、正向传播、相位条件抽样|IMPLEMENTED|统计验收 PARTIAL。近网扩充、正式建库及粒子级闭合 DEFERRED。|
|H32、Ge、分立 Pad、前端标定、噪声和 ADC、LHCb 接口|DEFERRED|未操作。|

## 1　审查与固定输入

实际项目为 `/home/thoriatong/workplace/B2BMM_Simulation`，分支 `feature/signal_response`，HEAD `c04fb9670f6733b00123e40beb339b9d4b00ea34`。开始时已有 README 修改及 signal、analysis、tests 等未跟踪文件，详见 [git.before](../results/07_verification/phase5_v1/git.before)。初查 WSL 未见运行中的输运或调度进程，磁盘可用约 816 GiB。未干预任何生产或 ANSYS 进程。没有提交、推送、切换分支或重装依赖。新建结果目录，旧结果与 archive 保留。README 只追加入口说明。

运行环境为 Ubuntu WSL、Miniforge hep_env，Python 3.12.13、NumPy 2.4.3、ROOT/PyROOT 6.38.04、CMake 3.28.3、GNU C++ 14.3.0。本地 Garfield++ 源码 HEAD `4186dfda3de9565e3cec8420d87af0d2d5002aa4`，程序链接 `~/garfieldpp/install`。源码 HEAD 只描述本地检视的版本。[环境与配置](../results/07_verification/phase5_v1/environment) · [事前 SHA256](../results/07_verification/phase5_v1/before.sha256) · [83 项复核](../results/07_verification/phase5_v1/after_check.log)。四个生产物理源文件、冻结 HEED、生产 manifest、原始场和旧 signal 未改。

Reference 的 ANSYS 目录为 `/mnt/f/ANSYScleanWork/B2B_MM/fieldmaps/B2B_3mm`。328160 节点，223906 单元。原网格、四个基底、DIRECT_CHECK、材料、几何和 SHA256 一起核对。沿用 [pilot 工作场](../results/03_single_electron/phase2_refpilot_1796377938/case/fieldmap_validation.json)，PRNSOL 的 SHA256 为 `1228d09f75ee3f9564e7bcc64b03c60fe4adc1e7621d334462a48918b0fa7b2d`。复用 [Iteration 3 权重势](../results/07_verification/iteration3_signal_20261210/weighting/) 和 288 点原生插值记录。物理工作点取实际场文件，未采用 defaults 的 650/700 V。

供电模式 AB，两侧阳极 0 V、网 −760 V、阴极 −1810 V。漂移间隙 3 mm，放大间隙 100 μm，简化直丝直径 23 μm，节距 78.153846 μm。Ar/CO₂/CF₄ = 45/15/40，293.15 K、760 Torr，Penning 关。ANSYS 以 mm 导入，几何量乘 0.1 转 cm。A/B 的 s 分别为 +1/−1。全局 z，局部 u=s(z−z_outer)，d=s(z−z_anode)，其中 z_outer=s·0.1123 cm，z_anode=s·0.1000 cm。横向镜像延拓，原始位置不折回，网孔相位取 frac(x/pitch)、frac(y/pitch)，网丝轴相位 0.5。单次 A/B 注入相互独立定义，旧镜像批次还有共享种子，不能当作共同粒子。

## 2　历史对账与离线重放

[审计 JSON](../results/07_verification/phase5_v1/audit/audit.json) · [出生索引和逐点 ROOT](../results/07_verification/phase5_v1/audit/data.root) · [逐注入 CSV](../results/07_verification/phase5_v1/audit/index.csv) · [出生位置和时间图](../results/07_verification/phase5_v1/figures/births.png)

|原 run|面|注入|出生点|网丝包络内|零电离 / 零收集|
|---|---|---:|---:|---:|---:|
|phase2_refpilot_1796377938|A|16|87064|1|5 / 5|
|同上|B|16|86370|3|3 / 3|
|phase2_ref64_1796378447|A|64|325236|7|12 / 12|
|同上|B|64|405830|6|13 / 13|

160 次注入，904500 次电离，其中 904483 在放大区，17 在网丝包络内，漂移区、区域外和场查询异常各 0。逐注入序号和 ni 全相符，无需补点。电子输运经 single_electron → ElectronTransport::simulate → AvalancheMicroscopic；SetUserHandleIonisation 记录碰撞的 x/y/z/t。安装树对应 Source/AvalancheMicroscopic.cc 的 CallUserHandles 在电离碰撞时调用，离子计数按 Particle::Ion 种子的 w 累加。激发转移也可能触发单独回调，当前配置关闭 Penning。旧 CSV 没有保存过程级别、离子化学种类或逐点独立测得的权重。当前单位电子路径、回调数和 ni 支持每个点按 +1e 计，不能推广到带权合并或其他过程。初级 HEED 正离子不在本模型。

phase02_reference_combined_20261205 按 run、side、event 回查全部旧字段，每面 240 次，已包含上述 80 次，未重复相加。三组镜像批次共享种子 2026120501–03，统计按面分开。全分母收集率 A 193/240，Wilson 95% [0.7493,0.8494]，B 189/240 [0.7314,0.8345]。含零的平均收集数 A 5750 [5020,6518]，B 6282 [5491,7178]，区间为注入级 500 次百分位自举。ne、ni、漂移存活、收集、信号效率需分别解释。

reference_readout_20261213 的 readout_smoke 无逐点电离文件。其每侧 event 0 与 pilot 首次注入种子、事件表全部字段、全部子代起点 (x,y,z,t) 多重集合、信号出生计数均相同，分别为 24713 和 1976 个。新同种子复核还重现全部端点和出生点。可据此绑定这两条历史。三条 π⁻ 的粒子输出有逐初级统计和收集记录，未建立逐电离回调文件的同源证明，未从电子时间矩或端点推造离子。

### 离子动力学、窗口与误差

`phase5/offline.cc` 独立运行，按 setupGas(false) 只配置气体，使用 Reference 工作场和 A/B/AB 三张权重势。每个离子用 AvalancheMC::DriftIon，保存原生漂移线，显式关闭扩散。模型为 v=μE，电流 iₖ=−q v·Ew,ₖ，Ew=−∇φw。φw 无量纲，Ew 为 cm⁻¹，qᵢ=+1.602176487×10⁻⁴ fC，qₑ 取负。每步 qΔφw 按跨格时间重叠分配，逐电极累加。时间积分与起终点 q[φw(end)−φw(birth)] 比较，另与同一原生路径的 Sensor 电流对照。Sensor 每次注入只 ClearSignal、NewSignal 一次。GetIonSignal 已为 fC/ns。独立积分复核共享原生轨迹，不能独立证明漂移方程正确。A+B=AB 在两种时间格逐格检验。时间格内近似恒流，步长变化单列。

离子种子由出生表 SHA256、面、event 和 ionisation 派生，记录实际 32 位值并核查碰撞。当前确定性漂移不需要扩散随机数。微观单电子序列的 Random::SetEngine 通过 std::bind 复制引擎；原 CollisionStream 通过指针恢复，粒子入口按 event/side/cluster/electron 逐初级设种。独立进程无需重绑电子引擎。未开启旧在线整雪崩离子模式，未修改其实现。验证包括指针重绑的合成序列及 B 面真实开关对照，见第 5 节。

**BLOCKED**　本机 Data 有 Ar⁺/Ar、CO₂⁺/CO₂、CF₄⁺/CF₄ 等表，缺少该三元气体的离子组成、有效 K₀(E/N)、扩散和转化模型。本机 MediumGas.cc 以表温压将 Td 乘 10⁻¹⁷ N 换成 V/cm，K₀ [cm²/(V·s)] 乘 10⁻⁹(T/273.15 K)/(p/760 Torr) 换为实际 μ [cm²/(V·ns)]。需核实原表标准状态，不能重复换算。工作点名义约 14 和 304 Td，局部场另计。[Ar–CO₂ 测量](https://doi.org/10.1088/1748-0221/10/01/P01010)和 [Ar–CF₄ 测量](https://doi.org/10.1088/1748-0221/13/04/P04012)为二元低压、10–25 Td 数据，无法确认本配方跨场区的输入。没有执行跨气体插值或外推。正式接口保持关闭。以下 μ=10⁻⁹ cm²/(V·ns) 是人工指定的实际常量，仅用于 TEST_ONLY。

[积分与回流图](../results/07_verification/phase5_v1/figures/TEST_ONLY_ions.png) · [数值交叉核验](../results/07_verification/phase5_v1/crosscheck.json) · [近轴个例](../results/07_verification/phase5_v1/TEST_ONLY_center/results.json)

- 平板 0.01 cm，出生于 d=0.004 cm、t=0.37 ns，E=1000 V/cm。两侧镜像，0、1、2 颗的原生漂移与 6000 ns 解析耗时、负电流、−0.6e/离子、前 800 ns 裁剪积分相符。终点最大时间差 0.003663 ns，10 ns 格最大电荷差 1.18×10⁻¹⁰ fC。多次 NewSignal 的平均行为已测试。
- 物理跟踪截止 120000 ns。原电子格中心 −50 至 800 ns，Δt=0.25 ns，左右边界 −50.125 和 800.125 ns；离子长格共用左边界，Δt=2.5 ns、48040 格。超时、数值失败、未识别边界不发布完整电流。回流按出生 u<0.020 cm 的全部正离子中首次由小到大穿过 u=0.020 cm 的轨迹计一次，不按收集电子数归一。终止面按原生状态与几何近邻 inferred，窗口截断独立记录。
- 每面仅取首、中、末 3 点。A 和 B 各 0/3 回流，6 条均止于推断网丝。AB 电极积分分别 −3.27789650×10⁻⁴、−3.55014652×10⁻⁴ fC，长窗原生与独立分格最大电流差 1.28×10⁻²¹ fC/ns 以内。另取 A 侧距孔轴最近的 ID 17130，回流 1/1，阴极附近结束于 85171.09 ns，短窗 −1.47423676×10⁻⁴ fC，余下净电荷 −1.38709×10⁻⁶ fC，约占全程净电荷 0.932%。不约束绝对积分或峰值。选择有偏且同次雪崩内相关，不能用这些计数估算总体回流或给独立二项区间。
- A 三点逆序复核，空间步长 0.5→0.25 μm，长格 2.5→1.25 ns。各端点时间、z、Q_AB 最大变化 0.330 ns、0.1295 μm、3.06×10⁻¹¹ fC。细时间格按电荷并回粗格后最大单格差 1.22×10⁻⁷ fC。步长和时间格同时改变，尚未分离误差。积分闭合不保证脉冲形状收敛。

### 联合成形

[解析对照图](../results/07_verification/phase5_v1/figures/TEST_ONLY_pair.png) · [重建表](../results/07_verification/phase5_v1/TEST_ONLY_pair/timing.csv)。另用匀强 10000 V/cm、人工电子速率 0.01 cm/ns 的同源解析对，离子历时 600 ns。先加电流再用归一化 CR-RC 核 h(t)=(t/τ)exp(1−t/τ)Θ(t)，τ=50 ns，负输入得到正输出。−50 ns 开始，零相位 25 ns 间隔 16 点。采样线性最大差 1.70×10⁻²⁰。下表为 TEST_ONLY 单对，无统计误差估计。

|AB 模型|积分 fC|峰值 norm|峰时 ns|连续 CFD20 ns|拟合 t20 ns|
|---|---:|---:|---:|---:|---:|
|电子|−6.409e−5|6.409e−5|50.50|4.572|4.572|
|正离子|−9.613e−5|2.177e−5|600.25|41.587|146.046|
|联合|−1.60218e−4|7.042e−5|57.75|4.974|13.340|
|收集代理|−1.60218e−4|1.60218e−4|50.75|4.734|4.734|

代理沿用旧常数 1.602176634×10⁻⁴ fC。慢离子输入与单冲激模板失配，联合拟合残差 RMS/幅度跨度约 0.107。正式 Reference 未执行 26689 条离子回放，抽样轨迹不能进入联合读出。时间窗内完整联合观测和全程电荷分列。

## 3　参考面与漂移传播

### 静电与气体系数

[原始场点 ROOT](../results/07_verification/phase5_v1/fields/fields.root) · [分位数、极值和权重势](../results/07_verification/phase5_v1/fields/results.json) · [场与权重势图](../results/07_verification/phase5_v1/figures/fields.png)。每面每深度在一个完整周期取 32×32 点，x,y=i·pitch/32，i=0…31。u 为 0.01、0.03、0.075、0.15、0.20、0.30、0.50、1.50、2.90、2.99 mm。20480 点均在气体，未见反向纵场或非有限值。各面 sEz、E横、|E|、三电极 φw 的均值、空间总体标准差、最小、5%、中位、95%、最大值见 JSON。规则空间采样的离散度不代表随机标准误。

|深度 mm|A/B 的 sEz 空间 SD，V/cm|A/B 平均横向场幅值，V/cm|
|---:|---:|---:|
|0.01|1756.67 / 1748.45|1539.82 / 1538.26|
|0.075|8.45 / 8.50|7.99 / 8.05|
|0.15|0.02023 / 0.02024|0.01920 / 0.01932|
|0.20|0.000357 / 0.000363|0.000344 / 0.000346|

0.20 mm 处 |E| 极值 A 3513.56498–3513.56647，B 3513.56531–3513.56686 V/cm。所有 u≥0.20 mm 采样点等权平均 3513.56589 V/cm，比名义值高 0.388%。简谐模式随 exp(−2πu/pitch) 衰减只解释空间尺度。0.20、1.50、2.99 mm 处 AB 平均权重势约 0.007157、0.003834、0.00002556。单个存活电子跨越已采样体区的权重势跨度对应净电荷量级 1.143×10⁻⁶ fC。两次 1.50 mm 注入由全程减下游得到 −5.324×10⁻⁷ fC 左右，符号与 −eΔφw 相符。零增益时弱感应也可能重要，不能由此忽略触发偏差。

[气体原表](../results/02_gas_transport/phase2_gas_1796377170/csv/gas_transport.csv) 对应相同气体、B=0、1 个 Magboltz 碰撞单位。该批次使用项目局部 FORMAT 修正库，本轮没有运行 Magboltz 扫描。3500 V/cm 处 v=0.01021579 cm/ns，D_L=0.00779716 √cm，D_T=0.01294657 √cm，η=0.00634566 cm⁻¹，α 返回 0。相对统计误差依次 0.0339%、5.61%、4.42%、50%、不可用。α 的零值不能解释为严格无倍增。表覆盖 100–150000 V/cm。在 3500 和 5000 两点间作线性灵敏度估算，3513.57 V/cm 对应 v=0.01021465，D_L=0.00779953，D_T=0.01298791，η=0.00915413，单位同前。η 对稀疏插值敏感，未据此调整正式参数。没有跨出表范围。

### 首穿越与状态

[观测表](../results/07_verification/phase5_v1/summary/observations.csv) · [相对时间与电流 ROOT](../results/07_verification/phase5_v1/summary/data.root) · [同轨迹多面图](../results/07_verification/phase5_v1/figures/reference.png) · [下游响应图](../results/07_verification/phase5_v1/figures/response.png)

分别观测 u=0.015、0.020、0.030 cm，仅在漂移侧。候选面 z_ref=±0.1323 cm。保留旧 measurePlanes 约束。原路径归属由每条原生电子种子的完整位置、时间、动能、随机方向、单位权重及回调时序检验。单次微观输运结束后，对初级路径找 s(z−z_ref) 由正到非正的首次夹区，按空间比例插值时间及位置。统计各次正向穿越和子代另计。不解析单步内往返。直接注入按 10⁻¹² cm 浮点相等容差识别，独立于上游分母。夹区宽度为时间定位信息，动能和方向只取相邻状态，不当作穿越点的测量。

对于 L=u_start−u_ref>0，名义近似为 S=exp(−ηL)，E[T]=L/v，SD(T)=D_L√L/v，SD(x)=SD(y)=D_T√L。扩散系数采用每 √cm 路程的宽度定义。首达与固定时刻空间分布不同。电子以 0.1 eV 各向同性注入。每面仅 1 条较深路径和 1 条直接路径，均完整。1.50→0.20 mm 的预测为 12.7254 ns、0.2752 ns、46.68 μm、S=0.999175。以下为逐注入值。

|侧与起点 mm|首穿越 ns|括区 ps|Δx, Δy μm|相位 x, y|夹区左右 eV|左 / 右 kz|
|---|---:|---:|---|---|---|---|
|A 1.50|12.69827|4.385|4.646, −2.875|0.460, 0.617|0.294 / 0.466|−0.084 / 0.999|
|B 1.50|12.62640|3.585|45.291, 21.477|0.536, 0.939|0.330 / 0.738|0.994 / 0.165|
|A 0.20|直接 t=0|0|0, 0|0.320, 0.659|初始 0.100|初始 0.186|
|B 0.20|直接 t=0|0|0, 0|0.029, 0.354|初始 0.100|初始 −0.363|

A、B 的时间残差分别 −0.0271、−0.0990 ns，归一值 −0.099、−0.360。每侧传播到达 1/1，Wilson 95% [0.207,1]，上游附着与电离各 0/1 [0,0.793]。在 0.20 mm 处均只有一次正向穿越，无子代穿越；0.30 mm 处 A/B 观察到 3/4 次正向穿越，检验了重复计数处理。不能由一条路径估标准差、扩散、能谱弛豫或低概率附着。直接注入的方向可以朝向阴极，首达条件可能限制方向，二者状态分布不能预设相同。

辅助对照用旧 5 μm 面，L=0.1495 cm，预测 14.634 ns、0.295 ns。A 抵达 239/240 [0.9768,0.9993]，1 次漂移附着，条件均值 14.642 [14.604,14.681] ns，样本标准差 0.305 [0.280,0.326] ns。B 抵达 240/240 [0.9842,1]，条件均值 14.667 [14.630,14.708] ns，样本标准差 0.307 [0.280,0.334] ns。自举区间见 crosscheck.json。该区间跨越近网非均匀场，只支持量级对照。

### 条件下游响应

从首次穿越时刻新建相对时钟，取插值位置作为积分起点，原路径其余顶点和所有后续子代保持原样，重新按 0.25 ns 时间格求电流。已经有更早电离者不生成单电子下游核，仍进入传播与完整注入统计。直接注入核与原电流核逐格对照。未在统计面重新调用雪崩。以下为 AB 电极，所有时间相对参考面，各行 1 次注入。

|面与起点 mm|收集数|首达 ns|重心 ns|下游电子 Q，fC|CFD20 ns|拟合 t20 ns|
|---|---:|---:|---:|---:|---:|---:|
|A 1.50|24106|2.2784|2.4345|−0.3857484|6.3903|6.3900|
|A 0.20|2962|2.5195|2.6239|−0.0475451|6.5303|6.5302|
|B 1.50|1930|2.7175|2.8125|−0.0300980|6.7316|6.7315|
|B 0.20|6244|2.4395|2.5545|−0.1005950|6.4809|6.4808|

每组零收集 0/1 [0,0.793]。4×4 相位分层仅 A 的 (1,2) 有各 1 条，B 连续漂移所在 (2,3) 无直接对照。A 的首达差 −0.2411 ns 和收集差 +21144 只描述两个不同历史，无法估计相位内方差。严禁把巨大单次增益涨落解释为系统性层间效应。各面、深度、trial/holdout 分开，按独立注入整体抽样；同一条路径不同面用配对时间差。统计输出给均值、样本标准差、分位数、增益相关和置信区间，n<4 不报告自举区间，未定义相关为 null。没有可分配到模型的电荷或时间误差预算，未设物理等效界，后续应预先指定并要求差异区间整体落在界内。

## 4　建库原型和统计成本

`phase5/library.py` 默认精确深度、同侧和相位格抽整条记录，保留零收集与弱电流。显式 use_bulk 时只允许向前传播。漂移时长按逆高斯首达模型抽取，均值 m=L/v，形状参数 m³/SD(T)²。给定 T 的单横向分量宽度 D_T√(vT)，独立 Bernoulli 存活按 S。忽略沿途电离、附着与首达的相关、初始非平衡、近阴极损失和上游电流，损失在这个下游模型中无贡献。短距离模型待验。未从 1.5 mm 旧核反卷积或截零负时间。

每个源电子使用原簇键、x/y/t 及侧面，保留同簇空间关联，条件格默认 8×8。缺相位、深度或分量报错。跨格平移按重叠分配电荷，超窗报错。上游传播只配 crossing 核，原创建时刻只加一次传播耗时。离子使用同键出生文件，以目标时刻减原核绝对时刻平移。近网 u<0.020 cm 只用独立精确节点，未实现未经验证的插值。旧 DepthResponse 和 ReferenceLibrary 格式未改变。

冻结 π⁻ 350 MeV/c 正入射、10000 个共同事件，588747 个漂移区电子中 38051 个在 0.20 mm 内，A 19668/289364，B 18383/299383。至少 1 个近网电子的事件 7913/10000 [0.7832,0.7992]。电子同簇相关，未当作 588747 次独立二项试验。即使体区模型最终获支持，仍需近网专用响应。先比较 0.20 mm 与 0.50、1.50、2.90、2.99 mm，再决定 0.01、0.03、0.075、0.15 mm 节点、留出中间点及正式样本规模。

|起点 mm|名义平均 ns|时间 SD ns|单分量 SD μm|名义附着率|95% 至少见 1 次所需 N|期望 25 次所需 N|
|---:|---:|---:|---:|---:|---:|---:|
|0.50|2.937|0.132|22.42|0.0190%|15737|131336|
|1.50|12.725|0.275|46.68|0.0825%|3632|30318|
|2.90|26.430|0.397|67.27|0.1712%|1749|14604|
|2.99|27.311|0.403|68.38|0.1769%|1693|14134|

表中样本量来自 ln(0.05)/ln S 及 25/(1−S) 向上取整，假设独立、无竞争损失。25 次仅对应约 20% 泊松相对误差，η 自身相对误差已有 50%。建议先用小批估计方差和覆盖率，避免为附着直接扩大整雪崩。若近似高斯，标准差相对标准误约 1/√[2(N−1)]，达到 5% 需约 201 条有效到达，仍需检查偏态和尾部。

四条微观记录实测每条 16.35–133.96 s、1.00–8.80 MB，均值 51.86 s、3.43 MB，包含独立进程启动和加载。单进程按一核粗算，20 条约 0.29 核时、69 MB，3632 条约 52 核时，30318 条约 437 核时。未计重复、汇总 ROOT 和 CSV、压缩差异及长尾负载。小样本为固定测试种子，不能作为吞吐承诺。离子每次含场加载和平板检查 7.34–9.14 s，样本仅 1–3 点，不能从总耗时可靠推算整雪崩成本。无节省倍数结论。

## 5　实际测试记录和 WSL 命令

- 修改前后分别用历史成对数据执行 tests/regression.py，9.64 / 18.79 s。单电子每面 8 次，端点 4581+11453，HEED 1 条径迹、21 簇、29 电子，旧列、端点、场哈希及 ROOT 旧数值零容差通过。[前](../results/07_verification/phase5_v1/baseline.log) · [后](../results/07_verification/phase5_v1/final_regression.log)。只重读 HEED 历史回归，没有启动新粒子生产。
- 初次编译失败（24.58 s，build.log），AvalancheMC::Point 不能直接作为 Garfield::Point，显式复制终点坐标后在新目录 build2 编译通过（29.53 s，含 CTest 2/2）。保留旧 PlaneObservation 初始化警告。独立源码由 scripts/prepare_reference_signal.sh、signal/reference_signal.patch 和 phase5/prepare.sh 生成。校验 build2/engine.sha256，运行时检查真实副本与 Phase 5 文件一致。[构建日志](../results/07_verification/phase5_v1/build2.log)。
- Python 旧测试 59/59（16.33 s，测试中的失败模拟为调度器夹具），新增 7/7（0.93 s），回归自检 3/3。无真实生产作业。[旧测试](../results/07_verification/phase5_v1/python.log) · [新测试](../results/07_verification/phase5_v1/newtests.log)。
- 旧 π⁻ 波形 431、1059、5464 共 37 初级，144 个不同零相位采样，最大差 2.22×10⁻¹⁶（25.53 s）。旧深度叠加最大差 1.11×10⁻¹⁶。三条低多重性模板不用于总体分布推断。[回放](../results/07_verification/phase5_v1/replay/replay.json) · [深度](../results/07_verification/phase5_v1/depth/depth_replay.json)。
- 审计 26.69 s，场探针进程 9.29 s。冒烟限每次 300 s，四条总墙钟 207.45 s。A/B 深处用 20261202/20261203，直接用 20361202/20361203。B 深处另做一次同种子对照（17.02 s），关闭新增观察及电离导出，事件、端点、原始电子电流、积分和末次输运后 16 次随机抽取 SHA256 完全相同。[对照](../results/07_verification/phase5_v1/control/identical.json)。没有超时补算。
- [汇总](../results/07_verification/phase5_v1/summary/summary.json) 2.15 s，ROOT 含 12 行观测、20406 行电流。交叉复核 1.38 s。各表回读总条数及首尾、每万条样本的各字段与 JSON，未宣称全部新 ROOT 逐值穷举。6 组 PNG/SVG 和 [ROOT 画布](../results/07_verification/phase5_v1/figures/figures.root) 回读通过。首版 plots 的对数横轴边界已在 figures 中修正，以 figures 为准。无 PDF。

### 初始化、只读检查与新建复核目录

以下命令在同一个 WSL Bash 会话中执行。目录 D 是本次交付，W 是复核新目录。脚本不替换生产文件。只读检查止于 sha256sum；后续审计读取旧输入并只写新目录。

```bash
set -e
cd /home/thoriatong/workplace/B2BMM_Simulation
unset LD_LIBRARY_PATH PYTHONPATH ROOTSYS CMAKE_PREFIX_PATH
export PATH="$HOME/miniforge3/envs/hep_env/bin:$PATH"
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate hep_env
source "$HOME/garfieldpp/install/share/Garfield/setupGarfield.sh"
export GARFIELD_INSTALL="$HOME/garfieldpp/install" B2B_CONDA_ENV=hep_env
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
V=results/07_verification
D=$V/phase5_v1
git status --short
df -h .
sha256sum -c "$D/before.sha256"
(cd "$D/build2" && sha256sum -c engine.sha256)
W=$V/p5_$(date +%Y%m%d_%H%M%S)
mkdir "$W"
python phase5/audit.py "$W/audit"
bash phase5/prepare.sh "$W/build2"
python -m unittest discover -s tests -p 'test_*.py'
python -m unittest discover -s phase5 -v
python tests/regression.py --self-test
python tests/regression.py \
  --single-before "$V/phase0/phase0_before_20261203_1796289731_single" \
  --single-after results/03_single_electron/iteration3_before_single_20261210 \
  --heed-before "$V/phase0/phase0_before_20261203_1796289731_heed" \
  --heed-after results/05_muon_response/iteration3_before_heed_20261210
bash scripts/replay_reference_readout.sh "$W/replay"
mkdir "$W/depth"
ln -s "$PWD/$V/reference_readout_20261213/engine" "$W/depth/engine"
ln -s "$PWD/$V/reference_readout_20261213/single_analysis" "$W/depth/single_analysis"
python tests/check_depth_replay.py "$W/depth" "$V/iteration3_signal_20261210/weighting"
```

### 场与少量离子测试，不调用电子雪崩

```bash
python phase5/offline.py "$W/build2" "$W/fields"
python phase5/offline.py "$W/build2" "$W/TEST_ONLY_A" --test phase5/TEST_ONLY.json --side A --audit "$W/audit"
python phase5/offline.py "$W/build2" "$W/TEST_ONLY_B" --test phase5/TEST_ONLY.json --side B --audit "$W/audit"
python phase5/offline.py "$W/build2" "$W/TEST_ONLY_Afine" --test phase5/TEST_ONLY_fine.json --side A --audit "$W/audit" --reverse
python phase5/offline.py "$W/build2" "$W/TEST_ONLY_center" --test phase5/TEST_ONLY.json --side A --audit "$W/audit" --center
python phase5/plate_joint.py "$W/TEST_ONLY_pair"
```

### 仅手动复现本轮微观冒烟

```bash
python phase5/plan.py "$W/build2" "$W/smoke" --smoke --execute --limit 4 --timeout 300
python phase5/control.py "$W/build2" "$W/smoke" "$W/control" --execute-one
python phase5/summary.py "$W/smoke" "$W/summary"
python phase5/check.py "$W" "$W/crosscheck.json"
python phase5/figures.py "$W" "$W/figures"
```

### 后续验证生产，由使用者手动启动

本次仅运行了 `python phase5/plan.py "$D/build2" "$D/manual"` 及加 `--resume` 的预览，均显示 planned only 20 of 20。下面直接复用已构建的 D，无需重做 W。默认每侧每深度 trial、holdout 各 1 次，20 次仅作成本试验。计划时可另取新目录及 --n N，每次恢复沿用原 N。trial 验证方法选择后再看 holdout，两组不得合并调参。独立种子为 500000000 + 100000×(4×深度索引+2×侧面索引+组索引)+组内序号，近网另加 10000000。各次独立进程、event=0。深度、组、侧面、种子和所有输入在 plan.json。

```bash
# 仅预览，未加 --execute 不运行
python phase5/plan.py "$D/build2" "$D/manual" --resume
# 以下各行由用户分次选择执行。每次至多两次新注入
python phase5/plan.py "$D/build2" "$D/manual" --resume --execute --limit 2 --timeout 600
# 检查日志之后才显式重试未验收项，先确认预览顺序和原进程已停止
python phase5/plan.py "$D/build2" "$D/manual" --resume --retry
python phase5/plan.py "$D/build2" "$D/manual" --resume --retry --execute --limit 1 --timeout 900
# 汇总包含覆盖率和未完成 ID。至少有一次验收成功后绘制观测图
O=$V/p5_summary_$(date +%Y%m%d_%H%M%S)
python phase5/summary.py "$D/manual" "$O"
python phase5/figures.py "$D" "$O/figures" --summary "$O"
```

新规模示例（只生成计划）为 `python phase5/plan.py "$D/build2" "$V/p5_trial_$(date +%s)" --n 10`。暂缓 --near。安全恢复按文件锁、验收哈希、已有尝试目录判断。中断后先查看对应 process.log 和 cost.json，未验收不当作零响应。普通 --resume 跳过已尝试项，--retry 允许重新尝试，按计划顺序也可能选中尚未开始的任务。每次创建新 try 目录，首个异常即停止。已验收项若哈希变化会报错。禁止因慢事件而只选择快速完成的样本作效率推断。

人工完整离子灵敏度试验尚未执行。仅当用户决定花费相应资源时，可对单次 B 注入执行以下命令。--attempt 也可指向新计划下已验收的 try 目录，替代 --audit。结果仍是 TEST_ONLY，不可写入正式库。

```bash
python phase5/offline.py "$D/build2" "$V/TEST_ONLY_B_full_$(date +%s)" \
  --test phase5/TEST_ONLY.json --side B --audit "$D/audit" --all-births --timeout 1800
```

## 6　交付文件

- 构建与观察见 `phase5/prepare.sh`、`Plane.hh`、`test_plane.cc`、`control.py`。运行副本内实际生成 single_electron.cc 和 CMakeLists.txt，不改根工程的生产目标。
- 审计与离线模型见 `common.py`、`audit.py`、`offline.cc`、`offline.py`、`TEST_ONLY.json`、`TEST_ONLY_fine.json`、`plate_joint.py`。
- 统计与库原型见 `plan.py`、`library.py`、`summary.py`、`figures.py`、`check.py`、`test_phase5.py`，均在 phase5 目录下。
- 文档为 README.md、docs/data_schema.md、docs/PHASE5_CRITERIA.md 和本报告。下一项物理判定依赖可靠三元气体离子参数、不同深度独立注入及事先指定的等效精度。保留当前工作点，不启动正式生产。
