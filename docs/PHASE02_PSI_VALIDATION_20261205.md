# Phase 0–2 续验收与 PSI π− 本征响应（2026-12-05）

**结论边界**：本次研究使用现有 3 mm 参考有限元模型；不是经过真实结构、空间电荷、感应信号或电子学标定的探测器性能计算。用户确认 π−、350 MeV/c、正入射、参考工作点。保持 ANSYS 原始文件、历史结果、软件环境和已有工作区改动；没有提交/推送。

## 1. 基线与实际软件验收

工作目录 `/home/thoriatong/workplace/B2BMM_Simulation`（Ubuntu WSL），现有 Miniforge `hep_env`：Python 3.12.13、ROOT 6.38.04、GNU C++ 14.3.0、Garfield++ 0.3、Magboltz 11.19。真实场图在 `/mnt/f/ANSYScleanWork/B2B_MM/fieldmaps/B2B_3mm`；项目内的对应路径指向同一输入。

证据集中于 [07_verification/phase02_physics_20261205](../results/07_verification/phase02_physics_20261205/)（下文称 V）。修改前 Git 状态、HEAD、源码/场图哈希已保留；全构建、CTest 1/1、Python unittest 29/29（原 27、追加 2 个）、回归自测 2/2 均实际运行通过。最终 9 个原始场图文件 SHA-256 逐一一致。原有 C++ 的 aggregate-initializer warning 保留，没有借此更改微观物理。

| 固定种子检查 | 真实结果 |
|---|---|
| 原 Phase 0/2 single & HEED 回归 | 16 个 single event、16034 个端点、2 个 HEED 侧记录、21 簇、29 电子，旧数值 CSV 及 ROOT 精确通过 |
| 新单电子前置运行 | 2/面，A 1076、B 5206 原生端点，所有 14 个旧字段与历史前缀相同 |
| 加入粒子类型前后 HEED μ 子 | 128 条同种子共同 μ 子；256 event-side、3075 clusters、8042 conduction electrons，所有旧 CSV 字段精确相同，也与旧 10000 条 μ 子前缀一致 |
| 新端点输出回归 | 旧 μ 子 event 8857 B-only：10 个源电子记录（含关闭侧）、35626 收集端点、2 侧事件、1 联合事件的旧字段精确相同 |
| 冻结批次续算 | 实际三个 event 1 批次通过加强的输入哈希、事件范围、实际供电、逐事件侧记录和 ROOT/端点验收 |

日志 V：`unittest_before.log`、`regression_before.log`、`baseline_regression_extended.json`、`unittest_campaign_final.log`、`regression_final.log`、`regression_selftest_final.log`、`build_final.log`、`ctest_final.log`、`field_after_check.log`、`campaign_acceptance.log`。固定种子回归是软件验收，不代表完全物理正确性。

## 2. 电场、几何和气体 — Task 1/2

### 2.1 实际静电场

3 mm 漂移参考，3D 单胞 pitch 78.154 μm、wire diameter 23 μm、现有 SOLID123 网格 328160 节点/223906 单元。放大间隙定义为网丝内包络到 Ge 等效面的 100 μm，网丝外包络距 Ge 123 μm；PCB 2 mm/εr=4.2。正的 HV 是幅值：Vmesh=−760 V、Vcathode=−1810 V、Vanode=0；名义 Eamp=76 kV/cm、Ed=3.5 kV/cm。A 面电子朝 −z、B 面朝 +z；E 为负电子速度的反方向。

直接解对照是历史非对称工作点（650/700 V、3500/1000 V/cm）**同一网格**，四基底叠加最大差 5.23×10⁻¹² V，RMS 6.59×10⁻¹³ V；参考工作点的电极节点误差 0 V，场写回误差 0 V。不是 760 V 工作点的新独立直接解，更不是 FEM 收敛。

| 实际参考中心区（每面每区 80 点） | A | B |
|---|---:|---:|
| 漂移区 mean outward Ez (V/cm) | 3513.566 | 3513.566 |
| 放大区 mean outward Ez (V/cm) | 72378.952 | 72380.019 |
| 漂移积分闭合 residual (V) | 2.58×10⁻⁸ | −1.69×10⁻⁹ |
| 放大积分闭合 residual (V) | 0.00731 | −0.000403 |

新 `sample_field.cc` 以 ComponentAnsys123 加载实际合成 PRNSOL。在固定 y 的真实气体网格采样 X-Z 截面、网丝局部、两条气体 z 线及配对场值。228 对气体点分别按 x、y 平移 2 pitch（镜像周期覆盖两个单胞），最大 |ΔV|=5.75×10⁻¹⁰ / 2.36×10⁻¹⁰ V；最大 |ΔE|=6.87×10⁻⁶ / 3.80×10⁻⁶ V/cm。全路径 z 反射的 228 对气体点包含网丝局部，最大 |ΔV|=0.176 V、|ΔE_reflect|=3202 V/cm；原中心区反射漂移最大 0.000373 V/cm、放大中心 304.5 V/cm。局部 E 的镜像误差明显大于中心区，不能宣称完全镜像或良好局部网格收敛。

数据为 [场图采样](../results/01_field_validation/phase02_field_sampling_20261205/) 的 `field_grid.csv`、`periodic_checks.csv` 和 V/figures_delivery/01_field；`field_samples.root` 保存两棵采样树，`figures.root` 保存实际绘图对象。

**几何/FEM BLOCKED**：网丝是同 z 正交圆柱相交并集，不是真实交织网。Ge 是连续 0 V 等效面，内部接地、Pad、贯通孔、70 μm 层没有分别建模。理想等势面可屏蔽内部静电影响，但真实表面电位降、几何位置/边缘/局部场不可由此推论；尤其提前电离和透过敏感。实查 2、3.5 mm 的上游场图目录空，未找到相匹配的独立 Single MM 或同几何细化网格。不要改 geometry.txt 代替 FEM。需要同尺度、材料及电极定义的 geometry.txt、NLIST、ELIST、MPLIST、四个 PHI 基底和独立 DIRECT_CHECK；同一实体至少增加局部 1.5 和 0.75 μm 目标网格，另提供真实网布编织、实测放大间隙、PCB/Ge/Pad CAD/Gerber。收敛方案见 [phase2_geometry_validation.md](phase2_geometry_validation.md)。

### 2.2 Magboltz

复核已有完整 19 点（0.1–10、40–150 kV/cm）数据：[phase2_gas_1796377170](../results/02_gas_transport/phase2_gas_1796377170/)。宏观、HEED 新 π−、微观三种配置中的 Ar/CO₂/CF₄=45/15/40、293.15 K、760 Torr、Penning disabled 一致。V/gas_consistency_current.json 含实际配置和动态库链接。宏观仅使用此前本地 Fortran FORMAT 逗号修正库，微观/HEED 使用安装库；原始与补丁源码/库哈希及低场对照已有记录，不能宣称原装高场 swarm 与补丁高场数值完全等价。宏观速度/扩散/反应系数不是微观内部碰撞数据，微观初始碰撞表 200 eV。

3500 V/cm 实测 swarm：v=0.01021579 cm/ns（原生 MC 相对误差 0.0339%）、D_L=0.00779716 √cm（5.61%）、D_T=0.01294657 √cm（4.42%）、α=0（此点 MC 未观测，不是严格为零的物理证明）、η=0.00634566 cm⁻¹（50%）。0.1495 cm 的 mid-drift 至 pre-Mesh 名义耗时 14.6342 ns，均匀场纵向扩散估计 σ_t=D_L√d/v≈0.295 ns；此模型忽略孔边场、非等距路径、初态弛豫和附着选择。α−η 未知协方差不制造误差条。V/figures_delivery/02_gas 的图是实际 19 点及可用 MC 误差，不插值冒充新模拟。

## 3. 单电子统计及参数扫描 — Task 1/3

定义：

| 量 | 分子 / 分母、适用范围 |
|---|---|
| drift survival | 初级通过 pre / pre 上游注入初级数 |
| conditional mesh | 初级通过 post / 通过 pre 的初级数 |
| primary transmission | 初级通 post / post 上游适用注入数 |
| lineage transmission | 至少一初级或其后代从上游通 post 的初级事例数 / 适用注入数 |
| crossing yield | 每适用事例初级首穿标记 + 子代从上游首穿数的均值（可以 >1） |
| native ne | Garfield++ 原生雪崩电子数，不是阳极收集数 |
| effective gain | ΣN_collected / 全部漂移区注入数，包含零 |
| operational intrinsic/amp-entry gain | ΣN_collected / 全部放大区入口注入数，包含零；从孔后直接注入，不等于真实透射电子能量、方向谱条件下的精确本征增益 |
| nonzero collection | N_collected>0 的注入事例 / 全部注入，非电子学信号效率 |

所有二项概率 Wilson 95% 区间；平均增益和时间采用样本 SEM。初级/子代从同一次连续 CPU 微观 step 回调识别，统计面不是物理界面；首穿插值只解析相邻步包络，重复穿越不重计；status −5结合等效网丝或阳极几何判定，Mesh 材料身份只能 inferred；阳极收集判据独立于原生 ne。未采样的时间为 NaN、JSON null。无收集事例保留。5 μm 是距真实网丝内/外包络的 pre/post 偏移；2、5、10、20 μm 同事件统计面诊断复用已有 80/侧记录。

### 3.1 独立与镜像参考样本

原有 80/面为两个独立 seed 批次（16+64），追加三个同位置镜像配对批次各 24/面、三个独立 A/B 批次 24+32+32/面。总计 **240/面（480 次初级注入）**，新 160/面；全部完成，含零增益、损失。使用相同实际气体、几何、输入场图哈希、0.1 eV 各向同性 mid-drift、5 μm 统计面、双面同时供电；未通过选择 seed 寻找期望趋势。详细 seed/run 关系保存在 [reference_summary.json](../results/03_single_electron/phase02_reference_combined_20261205/reference_summary.json) 和 `reference.root:ReferenceEvents`。

| 240/面汇总（条件样本另列） | A | B |
|---|---:|---:|
| pre survival | 239/240 | 240/240 |
| conditional initial Mesh | 197/239 | 192/240 |
| total initial post | 197/240 = .8208 | 192/240 = .8000 |
| 任一谱系 post | 201/240 | 194/240 |
| 总 post 穿越产额均值 | 1.1792 | 1.1958 |
| 非零收集（Wilson 95%） | 193/240=.8042 [.7493,.8494] | 189/240=.7875 [.7314,.8345] |
| effective gain mean±SEM | 5750.0±377.8 | 6281.9±421.8 |
| native ne mean | 5750.054 | 6282.017 |
| primary pre mean±SEM, ns | 14.64227±.01971 (239) | 14.66666±.01983 (240) |
| primary pre RMS, ns | .30406 | .30651 |
| 有收集首达 mean±SEM, ns | 15.29716±.02378 (193) | 15.31270±.02321 (189) |
| 最大单注入收集数 | 40305 | 35816 |

初级损失分类分别是 A/B：anode 149/144、mesh_or_amp_attachment 78/78、mesh_boundary_inferred 11/18、drift_attachment 2/0。收集事件可由后代贡献，不能以初级 anode 人数代替非零收集事件。零收集分别 47/51；gain 与 ne 虽高且均值接近，定义绝不等同。漂移观测与 d/v=14.6342 ns、纵向扩散估计 .295 ns 数量级相符，不能根据差异反推出真实场图已无偏或探测器已校准。

重点复核旧 **~0.095 ns** 时间差时，按取样设计分开：

| 比较（A−B） | 共同/有效样本 | Δmean±SE (ns) | 近似 95% 区间(ns) |
|---|---|---:|---|
| 历史独立 | 80/80 | −.09498±.04406 | [−.18134, −.00863] |
| 新独立 | 87/88 | +.04704±.04831 | [−.04766, +.14173] |
| 新镜像初始位置（配对差） | 72/72 | −.03275±.05149 | [−.13366,+.06817] |

旧值约 −2.16 SEM，但新独立方向反转、不显著；镜像位置 pair 平均差也包含 0。镜像是逐 event 相同 x、y，z 取反，碰撞随机流亦使用相同 seed，**方向未强制镜像**，按配对差统计而非假定独立。综合证据不支持稳定的 0.095 ns 系统性偏差；也非证明 A/B 完全等同，近网丝局部 FEM 镜像误差需独立收敛检查。

本轮六个新 AB 批次在各自 A/B 两程序并行下，从参数文件到完成分析的实测 wall 约 1000–1221 s / batch；总配对 wall 6708 s（不同批次也并行，非顺序墙钟总长）。以两程序全程占核的粗略上界约 42 s CPU/初级推估，将 240/面增到 1000/面尚需约 17.7 单核 process-hours（理想 12 worker 约 1.5h，未含资源/流程开销及长尾）。本轮 240/面是实际统计进度，1000/面尚未完成；后续以独立 seeds 分批增加而非复用已有 seed。比较高增益尾、空间电荷适用性仍 PARTIAL。

### 3.2 实际同轨迹多统计面

原始诊断 cohort 80/面（16+64），共一套连续微观轨迹的 4 个统计面。各项分母都是 80 适用注入：

| offset (μm) | A 初级 post / 任一谱系 | B 初级 post / 任一谱系 | A/B 全穿越产额均值 |
|---:|---:|---:|---:|
| 2 | 69 / 70 | 65 / 65 | 1.0125 / 0.9875 |
| 5 | 64 / 66 | 64 / 64 | 1.1000 / 1.1875 |
| 10 | 63 / 65 | 64 / 64 | 1.3750 / 1.5875 |
| 20 | 59 / 63 | 63 / 64 | 2.7000 / 3.1750 |

统计面下移会纳入更多放大区子代穿越，初级穿越概率却不必增加。A/B 分别记录电离回调：物理放大区 412292/492191、物理 Mesh 包络内 8/9、真正漂移区 0/0。不能把 post 统计面上游放大区的电离当成真正漂移区提前电离。首次放大区电离至末次电离（条件有效 A63/B64）均值 0.5493±0.0082 / 0.5613±0.0087 ns；这些是雪崩内发展时间的事例统计，不能把 90 万次电离看成独立事例。

### 3.3 扫描（PARTIAL：小样本）

实际复核 6 个旧点各 16 initial e（HV A-only、Ed B-only、depth A-only），另新算 5 个 A-only amp_entry 点各 4 initial e，关闭侧 HV/Ed=0；同一轴固定 seed，点间不是独立样本；不同新扫描使用独立 seed。所有点以已验证 3 mm FEM 供电组合生成，不应用于 2/3.5 mm。名义比 Eamp/Ed=HV/(.010 cm·Ed)。尤其 Ed 图中 effective 旧样本为 B-only、amp-entry 新样本为 A-only，不能拿它们相除估计严格的透过率。

| 模式 | HV (V) | Ed (V/cm) | Eamp/Ed | 适用初级 post | 全分母 gain mean±SEM |
|---|---:|---:|---:|---|---:|
| mid_drift HV | 740 | 3500 | 21.14 | 11/16 | 4506±1316 |
| mid_drift HV | 780 | 3500 | 22.29 | 15/16 | 11453±2270 |
| mid_drift Ed | 760 | 1000 | 76.00 | 16/16 | 6678±1357 |
| mid_drift Ed | 760 | 5000 | 15.20 | 11/16（pre 15/16） | 8411±2330 |
| amp_entry HV | 740 | 3500 | 21.14 | N/A | 8923±3116 |
| amp_entry HV | 760 | 3500 | 21.71 | N/A | 9611±3819 |
| amp_entry HV | 780 | 3500 | 22.29 | N/A | 18574±9604 |
| amp_entry Ed | 760 | 1000 | 76.00 | N/A | 6790±3588 |
| amp_entry Ed | 760 | 5000 | 15.20 | N/A | 4516±1374 |

深度扫描（固定 760 V/3500 V/cm）实际初态至 5 μm pre 面距离 0.0745、0.2245 cm，匀强场名义 7.2926、21.9758 ns，实测 7.3058±0.0457、22.1084±0.0898 ns（各16有效），事例间 RMS 0.1771±0.0178、0.3478±0.0493 ns（delta-method）；对应收集平均 5081±909、5910±1344，primary post=14/16、15/16。与漂移距离及扩散数量级合理相容，不预设扫描趋势为通过条件。新放大区注入从距 Ge 95 μm 的 post 面独立开始，0.1 eV 各向同性；所有 5×4 有收集不等于真实透网效率 100%，透网分母不可用。大统计误差及尾部限制比较；现有场图的几何/FEM 与空间电荷不确定度未量化，不能把高增益作为实验结论。

[scan_physics.json](../results/06_parameter_scans/phase02_scan_physics_20261205/scan_physics.json) 保留各计数、Wilson95、SEM、native ne、完整工作场、谱系/增益/时间定义，`scan_physics.root:ScanPhysics` 11 行。目录 `phase2_{hv,ed,depth}_1796378447` 及 `phase02_amp_{hv,ed}_20261205` 保留真实工作点、逐点运行状态和原始数据。

## 4. HEED π− — Task 4.1

实际改进 `primary_heed.cc` 和 runner，支持 `muon`（兼容旧默认）、`mu-/mu+/pi-/pi+`；pion 要显式电荷。本轮 π−：HEED API charge=−1、mass=139.57018 MeV/c²、p=350 MeV/c、β=0.9288695166。沿 −z 正入射（另独立 θ=30°、φ=45°），A 阴极侧入口在单胞均匀 x/y，B 侧沿同一路径、同一全局时钟传播。A/B 的 HEED 气体 slab 分开生成；同一事例共用入射粒子状态和飞行时间，忽略网丝、PCB 和材料中的能损/散射/次级生成。δ 电子输运及光子再吸收启用，Coulomb scattering off；cluster.energy 为转移能量，不等于真实局域沉积。最终导电电子坐标和时刻由 HEED 给出，不重复输运已由 HEED 配置处理的 δ 电子；原生能量/方向占位不用作物理初态。

历史五个 μ 子主批次确实为 41000 条（10000×4+1000，几何及动量各自 metadata）；它们不是 π−。新四个独立 π− 批次合计 **40000 条共同入射径迹、80000 个 event-side**：

| 工作条件 / run 后缀 | 每侧实际气体路径 (cm) | A 簇均值±SEM | B 簇均值±SEM | A 电子均值±SEM | B 电子均值±SEM | HEED C++ 时间(s) |
|---|---:|---:|---:|---:|---:|---:|
| ab2 | .199999 | 7.626±.028 | 7.638±.027 | 19.823±.335 | 19.542±.306 | 13.48 |
| ab3（正式冻结源） | .299999 | 11.455±.034 | 11.453±.034 | 28.936±.372 | 29.938±.432 | 15.65 |
| ab35 | .349999 | 13.389±.037 | 13.334±.037 | 34.683±.433 | 35.381±.526 | 18.37 |
| ab3_angle30 | .346409 | 13.190±.036 | 13.194±.036 | 34.177±.436 | 33.909±.418 | 17.94 |

路径按 d/cosθ；角度改变的不是正式 ANSYS 几何。HEED API ρ=38.1379/cm，实际八组计数密度 38.076–38.254/cm。3 mm 正入射共 229084 簇、588747 最终导电电子；最近簇均值 A/B 261.0/263.2 μm，有限板层条件泊松参考 262.17 μm；3 mm 相邻簇均值 236.9/236.8 μm，短于无限区间 1/ρ=262.2 μm（有限窗口截断及取样）。30° 最近 z 深度约 227.9/225.9 μm，相应路径分布不可直接与正入射混淆。2 mm 无簇 7/10000 与 8/10000，泊松 e^(−ρL)=4.87×10⁻⁴（期望约 4.9 个）；3 mm 两面均 0/10000，Wilson95 上限 3.84×10⁻⁴，与解析概率 1.07×10⁻⁵ 相容，不证实零概率。3 mm 的电子数有长尾（A/B median 20/参阅原 summary），A/B 簇与电子 Pearson r 仅 0.00112、−0.00724，这符合独立 slab 近似，不能预测真实双面读出相关性。每组保留 10000 源事件及全部零事件、簇/电子、相邻间距、最近距离、转移能量与 ROOT 回读。

数据位于 [04_primary_ionisation](../results/04_primary_ionisation/) 的 `psi_pi_minus_{ab2,ab3,ab35,ab3_angle30}_20261205`（种子依次 2026120512/11/13/14）；V/figures_delivery/04_primary 保存真实分布、路径变化、泊松参照和 A/B 配对图。

## 5. 完整 π− 事件 — Task 4.2–4.4

复用 HEED 冻结源、`ElectronTransport.hh` 和连续微观 avalanche，未增加第二套雪崩物理。源导电电子使用现有低能初始设置（0.1 eV、各向同性），保留其真实位置和时刻。新增每源电子原生终点 x/y/z/t 与 wall seconds，以及可选全原生终点 CSV/ROOT；没有收集的时间缺失，零响应留分母，未完成 batch 永不作为零响应。run ID / event / side / cluster / electron / endpoint 为联合主键。A-only / B-only 真正将关闭一侧 mesh/cathode 都设为 0 V，AB 两侧运行。另分别分析 AB_A、AB_B、AB_joint。

正式按源 event ID 顺序无响应筛选，先完成 0 和 1 两条；所有三种实际电场模式共 **6 个完成运行、86 次微观输运**（AB 43，分开供电合计另 43）。同源、同电子键和种子验证；各模式的 raw endpoint 及 collected arrivals 的计数、终止/几何判据、时刻聚合、ROOT 回读已核对。独立 Single MM 缺场图，BLOCKED。

### 5.1 两个实际共同事件示例（AB 同时工作）

| event | A/B 初级电子 | A/B N_collected | 总收集幅值(fC) | A/B 最早阳极 (ns) | t_min (ns) | t_avg (ns) | 联合收集重心 (ns) | 联合事例内 RMS (ns) |
|---|---|---|---:|---|---:|---:|---:|---:|
| 0 | 7/13 | 41227/78921 | 19.2498 | 23.3669/4.5686 | 4.5686 | 13.9678 | 20.8878 | 6.5411 |
| 1 | 14/9 | 79954/46540 | 20.2666 | 6.4884/1.9691 | 1.9691 | 4.2287 | 14.8637 | 7.7717 |

此处每面在实际 A-only / B-only 与 AB 投影的观察值完全相同：给定现有接地等效面、相同源与相同确定种子，另一侧开启与否未改变这两个事件活跃侧的输运结果。它是有限的受控比较，不能推导真实 PCB 没有串扰。每种模式实际 2/2 有收集，Wilson95 下限仅 0.342；单个最大 21018 收集电子，一条 π− 多初级合计超 10⁵ 个收集电子。未模拟气体空间电荷/同一雪崩或雪崩之间相互作用、Ge 充电；不校准增益/电荷结论，不能将该数值直接解释为真实 APV25 信号。

最近簇名义时间只用在气体内最近簇的位置、实际 β 共同时间和 v_d；first pre/post/ionisation 是不同电子可能产生的事件最小值，差值可为负，不是保证串行同一轨迹。收集电荷幅值 = N_collected × 1.602176634×10⁻⁴ fC；重心 = Σt_i/N_collected，联合重心按两侧收集数加权，不是两侧 t 的算术平均。两面至少有一侧有效时可定义 joint first；两面均缺失保持 NaN。t_min/t_avg 研究限定双侧都有效的共同事件。对于 AB 这两个首达时刻，样本 Cov(A,B)=21.9382 ns²，(VarA+VarB+2Cov)/4=47.4242 ns²，与 t_avg 样本方差一致。n=2 相关系数必然 ±1 或不可用；仅验证统计公式及事件关联，不报告为时间分辨率。汇总中当 n<4 时不报告退化的 delta-method RMS 误差。逐事件实际记录和共同有效集合也包括重心时间；后续应使用更多事件及 bootstrap/SEM。

### 5.2 真实成本和分批生产

[共同事件汇总](../results/05_muon_response/psi_pi_minus_campaign_comparison_20261205/)：`particle_comparison.root`（ParticleCaseEvents 10 行，ParticleCommonPairs 2 行）、配套 CSV/JSON。三种物理供电的六个 run 实测 `response_settings.elapsed_s`：

| event | A-only s | B-only s | AB s | 源初级数 |
|---|---:|---:|---:|---:|
| 0 | 315.38 | 514.13 | 800.44 | 20 |
| 1 | 503.17 | 267.98 | 715.72 | 23 |

总实际 transport process wall 3116.82 s/86=36.24 s/输运初级。并行测试现场 12 逻辑 CPU、23 GiB RAM（可用约 14 GiB）、896 GB available disk，6 个并发微观仿真进程约每个 0.85–1.1 GiB RSS、99% CPU（单时刻进程观察，不是峰值 tracing）；近似单核 CPU 时间与单程序 wall time 接近。10000 冻结源实际平均约 58.875 初级/π−，两个 pilot 的源电子数较少且保持无筛选。按 2000 条同入射、三种真实供电累计 2×58.875×2000 次初级输运，外推约 **2371 process-hours**，理想 12 worker 约 **198 h（8.2 天）**，还未计队列、构建、场图、长尾、资源竞争及失败重试，非保证。

六实体运行实际 CSV+ROOT 88.16 MB，全运行目录 164.59 MB；按两个 pilot 每事例大小外推 88.2 GB（纯结果）/164.6 GB（全目录），按全源平均电子数缩放纯结果约 241 GB。不同增益/电离尾、每批重建、重复场图都会改变实际占用；正式生产建议减少不必要的原始端点输出或增大合理 batch，保留物理统计所需的全部原始计数及到达信息，并按完整 run 范围归档。没有为降低成本截断雪崩。

本轮已制定冻结源 1–1999 的续算计划（1999×3=5997 个 case/range task，前 3 已通过，event 0 另做 pilot），实际只完成 2/2000 条共同入射，不能把计划当作产出。源 event 2 有 115 初级，计算成本显著；不能跳过。下一次可在常规使用现有 `hep_env` 后按原样续算：

~~~bash
python scripts/run_particle_batches.py --manifest results/05_muon_response/campaigns/psi_pi_minus_2000_20261205/campaign.json --resume --execute --workers 3 --max-new 3
~~~

批次严格检查源 hash、供电、run_status、事件范围、两侧 event keys、ROOT 检查；失败保留日志使用新 attempt ID，未完成/重复/边界不匹配不进入统计。独立 run source 在 `psi_pi_minus_event0_{A,B,AB}_20261205` 与 `psi_pi_minus_2000_20261205_{A,B,AB}_e1_n1_a1`。V/figures_delivery/05_particle 提供各供电/分析范围、两侧关联、min/avg 及实际端点时间分布。

## 6. 数据索引与图表使用

<!-- INSERT_AUDIT_FIGURES -->

## 7. 代码修改、实际命令及后续

| 文件 | 实际变更及物理目的 |
|---|---|
| `src/primary_heed.cc`, `scripts/run_primary_heed.sh`, `analysis/phase2_primary.py` | 有符号粒子选择、HEED 实际质量/电荷/β 元数据，保留 μ 子旧数值 |
| `src/muon_response.cc`, `scripts/run_muon_response.sh`, `analysis/phase2_muon.py` | 保留源终止状态位置时间、每初级实测耗时、可选全端点、ROOT/计数校验与配对时间协方差 |
| `analysis/phase2_extract_prefix.py` | 读取稳定完整行、严格验证完整事件前缀及可选端点，不把半事件计为零 |
| `src/sample_field.cc`, `CMakeLists.txt` | 原生同网格场截面、周期/镜像取样入口 |
| `scripts/run_particle_batches.py` | 共同事件范围冻结、可续算独立 attempt ID、实际完成检查 |
| `analysis/phase02_reference.py`, `phase02_scan_audit.py`, `phase02_particle_campaign.py` | 同口径实际统计与 ROOT 数据、样本分类、协方差及成本 |
| `analysis/audit_results.py`, `physics_visualization.py` | 现有数据只读审计、跨格式校对、统一 ROOT 绘图与 PNG/SVG |
| `tests/phase02_baseline.py`, `test_phase02_progress.py` | 新旧真实数据逐字段固定种子回归及小型软件测试 |

实际运行环境初始化（没有安装或更换依赖）：

~~~bash
source /home/thoriatong/miniforge3/etc/profile.d/conda.sh
conda activate hep_env
source /home/thoriatong/garfieldpp/install/share/Garfield/setupGarfield.sh
cmake -S . -B results/07_verification/phase02_physics_20261205/final_build -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=/home/thoriatong/garfieldpp/install -DPython3_EXECUTABLE=/home/thoriatong/miniforge3/envs/hep_env/bin/python
cmake --build results/07_verification/phase02_physics_20261205/final_build --parallel 2
ctest --test-dir results/07_verification/phase02_physics_20261205/final_build --output-on-failure
python -m unittest discover -s tests -v
python tests/regression.py --self-test
python tests/phase02_baseline.py results/07_verification/phase02_physics_20261205/baseline_regression_extended.json
~~~

代表性执行命令（run ID 已存在时不得再次执行同名；改用新的 run ID，原批次 metadata 保留全部参数）：

~~~bash
B2B_RUN_ID=psi_pi_minus_ab3_20261205 B2B_PRIMARY_PARTICLE=pi- B2B_MOMENTUM_EV=350000000 B2B_EVENTS=10000 B2B_HEED_SEED=2026120511 B2B_PRIMARY_SIDES=AB bash scripts/run_primary_heed.sh
B2B_RUN_ID=psi_pi_minus_event0_AB_20261205 B2B_PRIMARY_RUN=results/04_primary_ionisation/psi_pi_minus_ab3_20261205 B2B_GAS_RUN=results/02_gas_transport/phase2_gas_1796377170 B2B_EVENTS=1 B2B_MUON_START_EVENT=0 B2B_MUON_SEED=2026120521 B2B_ACTIVE_SIDES=AB B2B_HV_A=760 B2B_HV_B=760 B2B_ED_A=3500 B2B_ED_B=3500 B2B_OFF_HV=0 B2B_OFF_ED=0 B2B_MUON_ARRIVALS=1 B2B_PARTICLE_ENDPOINTS=1 B2B_TIMEOUT=7200 bash scripts/run_muon_response.sh
~~~

<!-- INSERT_COMMANDS_STATUS -->

优先级：①真实网丝/PCB 几何及同几何 FEM 细化输入；②继续独立单电子 seed 批次和物理收集/漂移不确定度；③推进共同无筛选 π− 事例并评估空间电荷适用性；④在同场/同气体/同几何实验数据上校准增益/Penning；⑤之后独立建设 Layer 5：真实 Pad/Ge/接地结构、权重势边界以及 Shockley–Ramo 电子/离子贡献和动态阻性层；Layer 6 再结合实际 APV25 transfer function、噪声、门限/采样、共同读出与实验定时定义。物理本征载流子首达不是电子学阈值时间，任何阶段都不把统计完备性等同于实验标定。
