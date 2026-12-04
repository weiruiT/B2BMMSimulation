# 数据结构、元数据与 ROOT 约定

每批在 `results/<run_id>/` 下创建独立目录，不覆盖旧批次。根目录名给出运行 ID；`run_parameters.json`、`environment.json` 和场图报告记录实际操作而不是只记录用户期望。相同 event ID 仅在同一批次和同一物理事件命名空间内有意义。单电子 A/B 是独立样本；HEED 才是真正的共同入射轨迹配对。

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

参数扫描：`results/scans/<scan_id>/root/scan_summary.root:ScanSummary` 一行/工作点/模拟面，保留实际 A/B mesh/cathode 电压、seed、注入模式/深度、效率各计数/区间、均值增益及涨落和条件时间。`scan_manifest.json` 保留每点原始 run ID 和成功/失败。未定义数值为 CSV 空/ROOT NaN，未定义整数为 −1。
