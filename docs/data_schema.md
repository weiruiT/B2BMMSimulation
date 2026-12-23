# 数据结构、元数据与 ROOT 约定

## Phase 5

**p5.2 离线扩展**　见 [AR_ION_PROXY](AR_ION_PROXY.md)。`AR_ION_PROXY.root` 内的 Metadata 包含模型、表哈希、输入和完成状态。mobility 前三行为 1000、3500、76000 V/cm 的换算检查，随后两行记录实际查询的最小与最大场强（无离子时省略）。仅完整、同源的注入生成 currents、shaped、timing、samples。currents.csv 和同名树按 (side,t_ns) 提供 I_e_fC_ns、I_ion_fC_ns、I_total_fC_ns。这里 side 指权重电极，注入侧见 Metadata.side。AR_ION_PROXY 为离子分量，IDEAL_ANODE_ELECTRON_PLUS_AR_ION_PROXY 为两分量之和，COLLECTION_ONLY_PROXY 仅用于比较。truncated 统计越过短窗口末端的轨迹数，complete 说明长窗内的输运是否完成。

[报告及运行方法](PHASE5_PRELIBRARY_REPORT.md)使用独立 p5.1 格式。保留 Phase 2 / Iteration 3 原始格式。所有目录均须新建，ROOT 与同目录 CSV、JSON 和哈希清单一起使用。下列键在相应运行目录内唯一。

- `audit/data.root` 的 Reference 以 (run_id,side,event) 关联 480 个原注入。BirthIndex 保留 160 个有电离诊断的注入及其 seed、initial_electron_id、ni、total、区域数、weight_e。BirthsA16/B16/A64/B64 各树以 Metadata.tables 给定原 run 和侧面，按 event 关联索引，再以 ionisation 区分同一注入的电离。x_cm、y_cm 未折回，z_cm 全局，t_ns 与原注入同钟，field_magnitude_Vcm 和 field_status 为出生处场查询。没有诊断的 run 不以空树表示。PrimaryPhase 的 depth_bin 为以 0.001、0.003、0.0075、0.015、0.020、0.05、0.15、0.29、0.299 cm 为分点的左闭区间编号 0–9，−1 为漂移区外。ix、iy 为 x/pitch 和 y/pitch 小数部分的八等分编号。
- `plan.json` 决定 task、fold、side、depth_um、seed、输入与构建。task/tryNNNN 下 event=0，每次只有一个初始电子；只用有 accepted.json 且文件哈希一致的尝试。原事件表、端点、四组旧面、出生点、signal_A 或 signal_B 的原电流、积分和网格一起保存。失败或中断保留 cost.json（有正常退出处理时）及日志。分母同时给计划覆盖率和已完成集合效率，缺失尝试无物理响应。
- `summary/data.root` 的 Surface 以 (task,ref_cm) 标识同一次注入的多个观测。eligible 表示从上游出发，direct 为面上注入。forward_count 为合格初始电子正向穿越次数，child_cross 为发生过正向穿越的子代路径条数，upstream_births 按空间计数，prior_births 按首次穿越前的时间计数（无穿越时此列不适用）。t_ns 为首穿越估计或直接注入时刻，bracket_ns 为右减左的完整夹区宽度。E_left/right_eV、k 向量是夹区两端状态，非插值处精确速度。dx_cm、dy_cm 是原坐标位移，phase_x/y 为周期相位。pull_t、pull_x/y 分母为预测时间与位置标准差。first_rel_ns、mean_rel_ns、Q_rel_fC、cfd_ns、fit_t20_ns 只在有 0.020 cm 对齐核时给出，时间缺失为 NaN，统计 JSON 为 null。
- Current 的 (task,kind,t_rel_ns) 给 A、B、AB 三个电极的平均电流 fC/ns。direct 为完整注入，crossing 为首穿越下游；以 Surface 行确定绝对时间原点。每条记录全体子代共用相同的时间平移。离线出生点取同一 task 的 `csv/validation_X.csv.ionisations.csv`，时间平移使用 assemble 返回的目标时刻减源时刻。模型为 electron、ion、joint 或 proxy，当前生产计划只保存 electron。
- `TEST_ONLY*/TEST_ONLY.root` 的 Metadata 标明选取的源与参数。tracks 的 id 为该注入的 ionisation，seed 是独立离子流，边界为几何推断。short、long 的 t_ns 为格中心，A/B/AB_fC_ns 和 native_* 单位 fC/ns，Q_*_fC 为带符号积分。partial 选择只代表所选粒子，未完成轨迹禁止合成。plate 的 sign、n 标识方向与同事件离子数。独立解析对照 TEST_ONLY_pair 的 timing、samples、shaped 按电极 side 和 model 组织，value_norm 为归一化响应。各目录 readback.json 给出条目与回读抽查数。

每批在 `results/<category>/<run_id>/` 下创建独立目录，不覆盖旧批次。根目录名给出运行 ID；`run_parameters.json`、`environment.json` 和场图报告记录实际操作而不是只记录用户期望。相同 event ID 仅在同一批次和同一物理事件命名空间内有意义。单电子 A/B 是独立样本；HEED 才是真正的共同入射轨迹配对。

## 1. 场图/元数据（既有兼容格式）

- `run_status.json`：执行状态 (`running`, `failed`, `completed`)，失败阶段/退出码；非完成批次不能纳入性能统计。
- `run_parameters.json`：事件数、注入模式、能量、随机种子、实际 field settings，源码和可执行程序 SHA256。修改后保存配置快照，便于复现。
- `environment.json`, `logs/pipeline.log`：探测软件路径及版本、构建和验收日志；`environment.sh` 为本机环境导出，不可当通用配置。
- `case/config.json`：基场来源、几何（mm）和 A/B 实际工作电势、场幅值。
- `case/fieldmap_validation.json`：基场和合成输出 SHA256，边界、覆盖、直接解差异、回读残差等；`case/PRNSOL.lis` 是节点电势（V）。
- `csv/field_probes.csv`：`side,region,x_cm,y_cm,z_cm,Ex_Vcm,Ey_Vcm,Ez_Vcm,V,status,is_gas`（每行一个场图查询点）。旧字段保留，附加验收量应明确区域与单位。

## 2. 单电子事件与端点（既有格式）

`csv/validation_{A,B}.csv` 每行一次独立注入；主键 `(run_id,side,event)`，初始电子 ID 在一次注入中只有 0。`seed` 为随机过程种子；`start_mode` 标明注入方式；`x0_cm,y0_cm,z0_cm` 给初始位置。`ne,ni` 是 Garfield++ `GetAvalancheSize` 的电子/离子计数，`n_endpoints` 是电子轨迹终点数（含被附着者），`n_collected` 是满足阳极判据的数量。不能把 `ne` 当作收集数。`t_first_ns,t_mean_ns,t_last_ns` 仅统计被收集电子的时间，无收集三者均为 NaN。

`csv/validation_{A,B}.csv.endpoints.csv` 每行一个电子轨迹终点；主键 `(run_id,side,event,endpoint)`。字段 `x0_cm,y0_cm,z0_cm,t0_ns,e0_eV`、`x1_cm,y1_cm,z1_cm,t1_ns,e1_eV` 表示该轨迹起点和终点，而非所有轨迹都使用事件注入时间；`status` 是库終止状态，`collected` 是 0/1 判据。endpoint ID 是返回顺序，不默认等于谱系 ID。

`summary.json` 含每面事件数、收集事件数、收集概率及 Wilson 95% 区间、平均收集数/注入电子、`mean_ne` 和条件首达均值/样本标准差、各终止状态计数、阳极容差敏感性。统计口径见 `physics_design.md`。ROOT `root/validation.root` 的树 `validation_A`、`validation_B` 各一行/事件，原始数值分支（旧格式为 Double_t），不含 `side` 和 `start_mode` 字符串；从 tree name 与 run metadata 还原。旧格式不保存端点 TTree，完整端点在 CSV。

## 3. 已有 HEED 格式

`heed_settings.json` 记录粒子、动量、β、种子、方向及是否启用输运；`csv/heed_events.csv` 每行一面，每径迹有 A/B 两行（`event,side,track_x_cm,track_y_cm,entry_z_cm,entry_t_ns,n_clusters,n_electrons,n_transported,n_collected,t_first_ns`）；`heed_clusters.csv` 记录 `(event,side,cluster,x_cm,y_cm,z_cm,t_ns,energy_eV,n_electrons)`；`heed_electrons.csv` 记录 `(event,side,cluster,electron,x_cm,y_cm,z_cm,t_ns,transported,n_collected,t_first_ns)`。簇 ID 在一面事件内，电子 ID 在一簇内顺序编号，非全局 ID；`transported=1` 只表示被接纳进入雪崩程序，不代表收集成功。`ionization` 模式不生成雪崩。

`heed_summary.json` 包含每面簇/电子/收集数量和条件时间、A/B 配对状态和条件首达差。`root/heed.root:heed_paired` 每径迹一行，公共 `event` 与 `a_`/`b_` 前缀的数值分支对应 CSV 两行。无真实 Pad 波形。

## 4. Phase 1 输出设计

ROOT 是主要可再分析的物理输出，保留既有 `validation_A/B` 树（仅实际模拟面），其一行对应一个初始电子事件，ElectronTransport/ArrivalTimes 就在这些树的新增字段内。计数和 ID 使用 Long64_t，物理量 Double_t，`side/start_mode/primary_loss_type` 使用 std::string。`Metadata`（运行 ID、配置快照及 hash、实际电压/气体、seed、轨迹观察方法等）、`FieldValidation`、`AvalancheSummary` 保存 JSON `TObjString`。写入后回读校验每个事件字段和对象内容。原有 ROOT 文件保留其既有格式。

| 新增事件字段 | 含义 |
|---|---|
| `initial_electron_id,creation_time_ns,initial_energy_eV,initial_kx/ky/kz` | 初级电子 ID=0，绝对创建时间，实际初始动能及本机库随机方向 |
| `pre_mesh_z_cm,post_mesh_z_cm,transmission_applicable,primary_reached_pre,primary_reached_post` | 两面统计面全局 z，适用与首穿越标志。放大区入口注入时适用=0，两个标志仅为未观察 |
| `primary_status,primary_loss_type` | 原生终止状态，以及 `anode`, `mesh_boundary_inferred`, `drift_attachment`, `mesh_or_amp_attachment`, `cathode_boundary`, `other_status`。仅对初始电子 |
| `pre_mesh_time_ns,post_mesh_time_ns,pre_cross_bracket_ns,post_cross_bracket_ns` | 初始轨迹首穿越的线性时间估计与相邻步夹区 |
| `first_ionization_amp_ns,n_ionizations_upstream_post` | 所有电子的事件最早放大区电离及 post 上游电离次数 |
| `descendants_crossed_post,descendants_born_downstream_post` | 子代由上游首穿越或在下游出生，单列计数 |
| `drift_time_ns,mesh_transit_time_ns,first_anode_minus_primary_post_ns,first_ionization_amp_minus_primary_post_ns` | 初始电子耗时及有符号事件时间差 |
| `anode_time_spread_ns,anode_arrival_range_ns` | 单事件收集时间总体 RMS 及 max−min |
| `effective_gain,collected_electron_charge_magnitude_fC` | 单次注入的 N_collected（含零）与收集电子电荷幅值 |

`summary.json` 增加全分母增益统计（mean/sample_std/SEM/relative_std、正增益频数与条件统计、零增益概率 Wilson95）、三项透网效率和收集效率的分子/分母/Wilson95、初级终止类、谱系诊断、各条件时间的样本数/均值/标准差/SEM。

输出层次：Summary 只保存事件表和相应 ROOT/summary，端点复核/容差敏感性为 null 并明示未独立复核。Standard 再保存全部端点以核对收集、到达与 RMS。Debug 再保存 `validation_X.csv.primary_path.csv` 的 `event,point,x_cm,y_cm,z_cm,t_ns,energy_eV,kx,ky,kz` 初级步进状态+端点以独立重构穿越时间。无定义时间为 NaN，无定义 JSON 统计为 null。

气体系数：`root/gas_transport.root:GasTransport` 一行/场强，`Metadata` JSON TNamed。指定场强 V/cm，速度 cm/ns，D_L/D_T √cm，α、η、α−η cm⁻¹，原生相对 MC 百分误差及请求碰撞单位。实际安装或本地格式修正的动态库路径及 SHA-256 纳入运行元数据。从实际场图派生计划时同时保存 `FieldValidation`。

参数扫描：`results/06_parameter_scans/<scan_id>/root/scan_summary.root:ScanSummary` 一行/工作点/模拟面，保留实际 A/B mesh/cathode 电压、seed、注入模式/深度、效率各计数/区间、均值增益及涨落和条件时间。`scan_manifest.json` 保留每点原始 run ID 和成功/失败。未定义数值为 CSV 空/ROOT NaN，未定义整数为 −1。

## Phase 2 数据集合

- `primary.root`：PrimaryEvents 每 event/side 一行（包括零簇/零电子）；PrimaryClusters 主键 (event,side,cluster)；PrimaryElectrons 主键 (event,side,cluster,electron)，存簇与最终电子各自位置、时钟、最近 Mesh 距离及板层内标识；Intercluster 保存沿径迹的相邻距离；PrimaryPaired 为 AB 联合簇/电子数，能量保留于各面 PrimaryEvents；Metadata、PrimarySettings、PrimarySummary 表示来源、气体、种子、假设。独立原始 CSV 保留。
- 可选单电子 Phase 2 诊断 `phase2_single.root`：MeshPlanesA/B 每事件/面/offset(µm) 一行，分别记录 pre/post 原始电子 eligibility/flag、第一次穿越、谱系穿越、下游出生等；IonisationsA/B 每次电离的位置/时间/区域及局部场强；IonisationSummaryA/B 每事件区域数和首次/发展时间统计。未把后代当初级电子，同一条轨迹只计一次。原 Phase 1 树和输出不变。
- `muon_response.root`：ElectronTransport 保存所有冻结源电子，含关闭侧/板层外/零收集，唯一键 (event,side,cluster,electron)，记录其种子、输运/损失、谱系、库 ne/ni、收集数、区域电离计数及时间。CollectedArrivals 保存每个收集端点的绝对 ns 和源电子键。MuonEvents 每 event/side 一行，包含源计数、阳极收集数、事件级时间、有效增益、收集电荷；MuonPaired 为一条 μ 子的 A/B 和联合量。Metadata/TimingSummary/AvalancheSummary 保留工作点和统计。Primary 数据由关联的冻结 HEED batch（metadata 的路径和哈希）给出。
- `muon_comparison.root` 的 MuonComparison 一行/事件/范围（实际 A-only / B-only、AB 的 A / B / joint），TimingSummary 保留各原生和共同有效集、配对差与事件 ID。
- JSON 统计包括 n、mean、总体 RMS(中心标准差)、sample_std、SEM、median、q16、q84、RMS delta-method 误差（样本不足 null）。无收集的时间 NaN；零初级事件的 gain 为 NaN 而不是删事件；所有 event 的响应效率按是否收集计，分母源事件总数。明确阳极收集与库计数 ne、谱系穿越产额的区别。

所有新 ROOT 读回检查条目数、抽样字段（首尾和每万条）、JSON 对象；旧数值回归仍逐字段精确检查。完整分母、分子、样本标识可从原始表重算。见 [Phase 2 报告](PHASE2_REPORT.md)。

## PSI π− 续验收数据（2026-12-05）

- `primary_settings.json` 新增 `particle`、`charge_e`（带符号，单位 e）、`mass_eV_c2`（eV/c²）；旧无此字段的运行按原 `muon` 默认选择解释，不改写旧文件。350 MeV/c π− 为 `particle=pi-`、`charge_e=-1`，`momentum_eV_c=350000000`；`paired_common_particle` 表示共同入射事件，`paired_common_muon` 只对 μ 子为真。
- `ElectronTransport` 新增 `primary_end_{x,y,z}_cm,primary_end_t_ns`（原生初级路径的终点，未输运则 NaN），`seed_elapsed_s`（每次初级输运及端点写入的实际墙钟耗时，未输运为零）；`MuonEvents` / `MuonPaired` 增加 `nearest_cluster_distance_cm` 与 `seed_elapsed_s`（同范围合计）。树名 `MuonEvents` 保留以兼容已有代码，不限定入射粒子必须是 μ 子，实际 species 由 metadata 决定。
- `B2B_PARTICLE_ENDPOINTS=1` 时启用 `csv/electron_endpoints.csv`、`ElectronEndpoints` TTree。主键 `(run_id,event,side,cluster,electron,endpoint)`；每行是实际库轨迹终点，存原生起/止位置 cm、时间 ns、能量 eV、`status`、`collected` 0/1。不能将 endpoint 返回索引作为谱系 ID。计数与原生 n_endpoints、阳极收集几何与 status、收集时间统计均核对。
- `ParticlePairTiming` / `csv/particle_pair_timing.csv`：AB 共同源事例的两面都有效条件下最早阳极及收集电荷重心的 min 和算术平均；两侧均未收集或单侧未收集时这个**双有效**统计缺失，不能与至少一侧有效的 joint first 混淆。JSON 保留协方差和共同事例 ID。
- `ReferenceEvents`：完整同工作点参考注入的逐事件联合表，含原 run ID/side/seed；`ScanPhysics`：同扫描定义的每物理工作点统计，`Eamp_over_Ed` 是名义 HV/放大间距/Ed，`gain_mean` 是所有注入的平均收集数；amp_entry 时透网不适用。原 CSV/ROOT 及条件详见 [续验收报告](PHASE02_PSI_VALIDATION_20261205.md)。
- `ParticleCaseEvents` 一行/已算完 event/物理或分析范围（actual_A、actual_B、AB_A、AB_B、AB_joint）；`ParticleCommonPairs` 一行/三种供电都算完事例。保留缺失时刻、零收集，配对比较只用共同有效集合。n<4 的派生粒子比较报告不输出退化的 RMS delta-method 不确定度，不能把小样本的散布当成实验分辨率。
- `FieldGrid` 保存坐标cm、potential_V、Ex/Ey/Ez/E_Vcm、原生状态及 is_gas 旗标；`PeriodicChecks` 是配对场点的原生电势/场向量差，`delta_E*` 单位 V/cm（z 镜像的比较已反转 Ez）。不是 FEM 不同网格的差。
- `figures.root` 保存实际数据生成的 ROOT TCanvas、TH1/TH2、TGraph 等绘图对象，PNG/SVG 与 `plot_index.json` 同目录，图中有效样本、单位、截断/条件写明。所有图都不是独立模拟结果，源数据必须同时保留。

## 2026-12-08 生产计划、共同样本及统计

- campaign.json：每个 `task` 是一个固定 event range × 物理供电 case（A/B/AB），不是一个粒子事例。`accepted_run` 指向实际验收成功的 attempt。新 attempt 保存 `run_id,status,pid,timeout_s,observed_timeout_s,timeout_confirmed,started_at_utc,finished_at_utc,exit_code,wall_s,stage,failure_reason`。历史缺失字段未知，不补填虚构时间。原默认 timeout 保留；只改变新尝试。
- `campaign_status.json`、`attempts.csv`、`incomplete_events.csv`：实际接受数/验证数、共同 IDs 和连续区间、各缺失任务最后状态及冻结源计数、累计/估计 process wall 时间、逻辑和已分配字节。不是实验效率。
- `ParticleCaseEvents` 保留选定源 ID 范围所有完整 native case-event（当前 1003 行）；`cases` 统计仅共同 IDs（当前每范围 200），`native_cases` 单列原生范围计数；`common_valid_by_observable` 保存跨范围共同有效 IDs，`ParticleCommonPairs` 保留 200 个共同事例和双有效 min/avg 时间。零收集进入效率，未计算完的工况不计零。
- `SourceSelection` / source_selection.csv：每个预定源 event 的 A/B/AB 初级电子计数及 common / A / B / AB 完成标记（完整冻结源，无响应值）。`selection_bias` 比较目标、共同完成及缺失源的计数分位数；不对缺失响应插补。
- `Stability` / stability.csv：按源 ID 升序累积 **已完成共同** 样本数（可以跳过缺失 ID），最后 ID、范围、观测量、有效 n、均值、SEM、sample STD、非参数 bootstrap95 标准差区间、分位数。时间单位 ns，电荷 fC，电子数 dimensionless count。严格连续样本使用 `--first-contiguous N`，否则允许报告缺失。
- 详细统计包含 min/max、Q05/Q16/Q50/Q84/Q95/Q99、中央68%半宽、均值SEM、sample STD(n−1)、总体中心RMS(n)，事件级 percentile bootstrap 的分析 seed 和重复次数；A/B 关联以配对事件为单位 resample，不以雪崩电子作为独立样本。n<4 不报告退化 bootstrap/RMS误差。`before_after` 仅在同冻结源且旧共同IDs包含于新集合时提供，不自动假定缺失事例响应。
