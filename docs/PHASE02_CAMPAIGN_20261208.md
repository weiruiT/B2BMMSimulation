# PSI π− 共同事例生产管理、续算与实际 200 条事例统计

日期：2026-12-08。**本轮没有启动新的微观雪崩生产或修改 campaign.json。** 仅开发调度/验收/分析代码，读取实际已完成的历史结果，执行小型软件测试和 ROOT 回读。三种供电是现有 3 mm B2B 参考场模型，不是独立 Single MM 实验；Layer 5/6、真实网丝/PCB 几何及 FEM 收敛、2/3.5 mm 和独立 Single MM 场图仍未完成。

## 1. 基线和当前进度（实际重新验收）

工作目录 `/home/thoriatong/workplace/B2BMM_Simulation`，WSL Ubuntu，现有 `hep_env` 中 Python 3.12、ROOT/PyROOT 6.38.04、Garfield++ 安装 `/home/thoriatong/garfieldpp/install`。粒子 π−、350 MeV/c、正入射，3 mm，Ar/CO₂/CF₄=45/15/40、293.15 K、760 Torr、Penning disabled；活跃侧 Vanode=0、Vmesh=−760 V、Vcathode=−1810 V，关闭侧 mesh/cathode 0 V。冻结初级源 `psi_pi_minus_ab3_20261205` 和气体表 `phase2_gas_1796377170` 未改变。微观种子 2026120521。

V = [results/07_verification/phase02_campaign_20261208](../results/07_verification/phase02_campaign_20261208/)；S = [实际 200 条分析目录](../results/05_muon_response/psi_pi_minus_common200_20261208/)。

- 当前 manifest 1–1999、三种工况合计 5997 个计划任务。已接受 **600** 个任务，其中 **199** 条三工况完整共同事例，另三个缺失事例各有一个工况已完成。独立 event 0 三工况不在 manifest 内，追加后 **200** 条共同事例。
- [最终生产状态](../results/07_verification/phase02_campaign_20261208/production_status_final/campaign_status.json)：603 份实际 ROOT（600 + 3），全部重新打开，核对 ROOT 的 Metadata/TimingSummary/AvalancheSummary、MuonEvents/MuonPaired/ElectronTransport 树逐行身份和计数、ParticlePairTiming/CollectedArrivals/ElectronEndpoints 条目数；deep-root 再执行原生终点 `collected==1` 计数。全部通过，0 错误。冻结 HEED 各面计数、物理电势、场图与核心源码 provenance 均核对。CSV 逐初级合计与事件表、JSON、ROOT 互相一致。巨大的原始端点 CSV 不重新逐字节扫描；新运行在原来的 phase2_muon 内本来就会完整验证这些记录。
- 当前完整 ID 为 0–10、12–150、152–179、181–202。期望 203 条，实际 200；不把未完成事例当作零响应，不称已经连续完整。

| 含 event 0 的已验证工况 | 事件数 | 活跃侧源初级电子 | 实际输运初级 | 原生终点 | 阳极收集 |
|---|---:|---:|---:|---:|---:|
| A-only | 202 | 5266 | 5266 | 34858452 | 33981671 |
| B-only | 201 | 5224 | 5224 | 33040549 | 32206546 |
| AB | 200 | 10399 | 10399 | 67244052 | 65549755 |

| 缺失 event | A 初级 | B 初级 | 未完成运行 | 历史最后超时 |
|---:|---:|---:|---|---:|
| 11 | 14 | 507 | B-only、AB | 7200 s |
| 151 | 345 | 31 | A-only、AB | 7200 s |
| 180 | 46 | 236 | B-only、AB | 7200 s |

六个均为 `stage=transport, exit_code=124`，曾尝试两次（11 两工况）或一次（151、180）。有效单面结果保留，部分雪崩输出不合并成完整事例。累计 attempt 状态：600 completed、92 failed、10 interrupted，5391 任务未尝试，96 次重试（每任务超过首尝试的次数），当前无 live worker。

失败/中断原因：85 failed 位于 environment、10 interrupted 位于 environment、6 transport timeout、另 1 failed 为中断退出。环境故障与真实输运超时不同。例如 event11 B 的 a1 有 `environment.json` 显示 root-config 6.38.04 正常，而 PyROOT exit139 / ROOT_Foundation_C 等模块失败；此前已查明混入跨版本 ROOT 路径。a2 则进入微观输运，7200 s 超时。当前清理环境后通过实际 ROOT 导入（见 V/environment_and_inputs_final.log），不重新安装任何软件。

### 计算和磁盘成本（真实记录）

| 量 | 数值 |
|---|---:|
| manifest 已知 attempt wall-s 求和 | 936427 s ≈260.12 h |
| 无可靠 wall-s 的旧 attempt | 10 |
| live worker | 0 |
| 603 份接受记录实际 transport elapsed 求和 | 846515 s ≈235.14 h |
| 输运初级电子 | 20889 |
| 实测平均每输运初级 | 40.52 s |
| 已有接受运行 CSV+ROOT | 24.00 GB |
| 全 campaign attempt + pilot 运行逻辑字节 | 32.74 GB |
| 实际分配字节（inode 去重） | 32.96 GB |
| 当前 WSL 文件系统可用 | 约 928 GB |

均为实测文件大小/并发各 process wall 时间的求和，不是从启动到完成的自然时间，也不是 CPU profiler 数据。根据实际冻结 HEED 余项数而非简单取平均：

| 分析范围 | 缺失工况任务 | 预计初级输运 | 粗估 process-hours | 粗估新增 CSV+ROOT |
|---|---:|---:|---:|---:|
| 补齐 0–202 | 6 | 2267 | 25.52 h | 2.60 GB |
| 完整计划至 1999 | 5397 | 213577 | 2404 h | 245.4 GB |

六项极重长尾负载不均，以 3 workers 的理想总吞吐折算约 8.5 h，实际可能更长；28800 s 是每次 transport 阶段的上限，不含初始化/构建/分析，不保证补算完成。全计划 12 workers 理想下限约 200.3 h，实际还受内存、构建、峰值、大增益、失败/重试影响。当前完成记录本身漏掉重尾，故估算可能偏低。没有任意截断雪崩或跳过高初级电子数事例。

## 2. 调度与验收功能

`scripts/run_particle_batches.py` 保留原 `--resume --execute`，完善：

- `--attempt-timeout SECONDS` 仅改变本次新尝试的 `B2B_TIMEOUT`，不改变 manifest 原始 timeout 7200。既有 run 参数会保存实际 timeout；新 attempt 记录 requested/observed timeout、是否一致、开始/结束 UTC、PID、退出码、实测 wall、最终状态、阶段和原因。历史缺项保持未知，不伪造；状态工具可从实际 run_parameters 补查。
- `--through-event N` 包含 N；不启动超出范围的整个 batch。精确指定 `--task EVENT:A|B|AB` 可重复，不能拆散已存在的 multi-event batch。不加 `--execute` 为只读预览。
- 已接受任务先以实际 ROOT/CSV/JSON 重新验收，不重复计算；验收失败停止而不静默覆盖。冻结源、基底场、几何、工作场、核心 C++、defaults、seed 固定。新尝试使用新 run ID，不覆盖旧 CSV/ROOT/日志。
- `campaign.json.lock` 的 Linux flock 从读取到执行期间独占，另一个新控制器不能同时写。atomic replace+fsync 写 manifest；为避免控制器意外退出后残留 native worker，扫描真实子进程继承的 B2B_RUN_ID，而不以旧 PID 是否被复用作为唯一依据；仍运行时拒绝再次调度。已经完成的孤立 attempt 可以重新验收接受，未开始、失败、中断分别识别。Ctrl-C 停止队列新启动，并让当前子进程记录最终状态；强杀控制器后需等待真实子进程退出再恢复。
- 发生 environment/launch/acceptance 问题停止后续队列启动，保留在途任务和结果；单个真实 transport timeout 不阻止其他任务继续。**续算针对整个原有 event/case，以相同冻结源及 seed 重新运行。没有 Garfield++ 轨迹级断点，因此不是从超时的微观状态精确恢复。**

`scripts/campaign_status.py` 可独立运行，默认实际 ROOT 回读，`--deep-root` 另核对所有原生终点收集标志。可用 `--through-event` 显示目标范围，`--metadata-only` 是较快的 CSV/metadata 检查而非完整 ROOT 验收，`--no-disk-walk` 跳过磁盘递归统计。输出包含状态、完整连续区间、真实缺失工况及各自最后 attempt、实际耗时、磁盘、预计余项成本；`--output` 使用新目录保存 JSON、attempts.csv 和 incomplete_events.csv。

## 3. 实际当前 200 个共同事例的物理结果

使用 S/particle_comparison.json、particle_case_events.csv 和 particle_common_pairs.csv。共同事例选择仅接受三种物理供电均完全结束的 IDs，200 条 A/B 同时有非零阳极收集。另 202 条 A-only 和 201 条 B-only 原生有效运行在 `native_cases` 单列，不混入主比较。

### 初级电离、电荷与效率

| 范围 | 初级数均值 / 中位数 | 平均阳极收集电子数 | 收集电荷均值 ± SEM (fC) | 电荷中位数 / Q95 / Q99 (fC) |
|---|---:|---:|---:|---:|
| A-only（AB_A 相同） | 26.030 / 19.5 | 167809.58 | 26.886 ± 1.527 | 20.824 / 67.532 / 121.333 |
| B-only（AB_B 相同） | 25.965 / 21 | 159939.20 | 25.625 ± 1.373 | 20.230 / 65.669 / 98.161 |
| AB joint | 51.995 / 45 | 327748.78 | 52.511 ± 2.006 | 45.128 / 124.854 / 143.511 |

五个分析范围的非零收集均为 200/200=100%，Wilson95 [98.115%,100%]；这只是现有共同完成 cohort 的本征阳极非零收集概率，**不是实验探测效率或全源无偏估计**。真实无收集事件进入分母；未完成事例不进入分母、不填零。电荷幅值来自原代码的 N_collected × 1.602176487×10⁻⁴ fC（物理常数保留 legacy，不改变历史数值）。不代表 Shockley–Ramo 感应信号。A/B 收集电荷样本协方差 −19.45 fC²、Pearson r=−0.0464，bootstrap95 [−0.1367,0.0533]。

### 阳极首达时间

表中 t 为共同的绝对时间基准。所有配对时间在两面均收集的同一 200 IDs 计算；误差为事件级 1000 次 nonparametric bootstrap percentile 95%（分析 seed 20261208，区别于物理 seed）。sample STD 使用 n−1，RMS 定义为总体中心标准差；同时报告中位数及 16/84 分位数，不以高斯拟合解释偏态长尾。

| 首达时间(ns) | 均值 ± SEM | 中位数 | Q16–Q84 | 事例间 sample STD（bootstrap95） |
|---|---:|---:|---:|---:|
| A | 3.429 ± .204 | 2.541 | 1.158–5.695 | 2.885 [2.223,3.541] |
| B | 3.270 ± .175 | 2.490 | 1.101–5.153 | 2.472 [2.123,2.800] |
| t_min / AB joint | 1.940 ± .087 | 1.548 | .849–3.099 | 1.228 [1.055,1.400] |
| t_avg（两侧算术平均） | 3.350 ± .130 | 2.943 | 1.649–5.126 | 1.833 [1.560,2.139] |

首达事件 A/B Cov=−0.4993 ns²、r=−0.0700，bootstrap95 r∈[−0.1867,0.0398]。方差公式 max/min 比较不能简单将独立标准差相加。实际闭合 `Var((t_A+t_B)/2)=3.358768 ns²`，与 (VarA+VarB+2Cov)/4 一致。

### 收集电荷到达时间重心及内部时间展宽

| 重心时间(ns) | 均值 ± SEM | 中位数 | Q16–Q84 | 事例间 sample STD（bootstrap95） |
|---|---:|---:|---:|---:|
| A | 15.397 ± .299 | 15.280 | 10.945–19.426 | 4.222 [3.828,4.614] |
| B | 15.882 ± .293 | 16.100 | 11.481–20.059 | 4.148 [3.744,4.510] |
| 两侧重心时间的 min | 13.081 ± .236 | 13.267 | 9.255–16.403 | 3.335 [3.055,3.616] |
| 两侧重心时间的算术平均 | 15.639 ± .195 | 15.706 | 12.924–18.288 | 2.763 [2.481,3.001] |
| AB 联合收集电荷加权重心 | 15.635 ± .229 | 15.681 | 12.459–18.525 | 3.244 [2.911,3.573] |

两侧重心 Cov=−2.249 ns²、r=−0.1284，bootstrap95 [−0.2605,0.0050]；算术平均方差闭合 7.634182 ns²。AB 联合重心是 ΣQside·tside/ΣQside，并不等于两侧重心算术平均。

A/B/AB 的平均单事例内部电子到达 RMS 分别约 7.226/7.254/7.802 ns。这里是一条 π− 在多个初级位置形成的电子群体时间展宽，不能和事例间首达 sample STD、单电子雪崩内部约45 ps相混淆。

所有 200 个共同 IDs 的 actual_A 与 AB_A、actual_B 与 AB_B 的电荷、首达、重心、内部 RMS 逐值完全相同（共享冻结源和随机种子、当前连续接地等效面的屏蔽、未考虑雪崩相互作用）。不是实际 PCB、Ge 或电路无串扰的证明。双面 t_min 在当前样本中明显缩小本征载流子时间散布，但仍不是实验读出时间分辨率。

### 缺失选择偏差（重要）

| HEED 冻结源 cohort | 事例数 | A+B 平均初级数 | 中位数 | 95% 分位数 | 最大值 |
|---|---:|---:|---:|---:|---:|
| 已完成共同事件 | 200 | 51.995 | 45 | 111.2 | 164 |
| 预定 0–202 | 203 | 57.034 | 45 | 119.9 | 521 |
| 三条缺失事件 | 3 | 393 | 376 | 506.5 | 521 |

缺失三条源初级数分别 521、376、282，合计 1179 个，占目标范围源初级数的约10.18%，而事件只占1.48%。完整共同 cohort 的源初级均值比全目标范围低约8.84%。因此缺失是显著的长尾选择问题，可能影响平均电荷和时间尾部；不能从源码初级数推造未计算响应，也不能通过删去长尾使结果更稳定。真实 203 条比较要等待六项补算后才可生成。

## 4. 输出与图像索引

统一输出目录 S（不覆盖历史数据）：ROOT `particle_comparison.root`，JSON `particle_comparison.json`，CSV `particle_case_events.csv`（1003 native case-event 行，包含 3 个非共同已完成单侧记录，主比较通过 common_event_ids 选择 1000 行）、`particle_common_pairs.csv`（200行）、`source_selection.csv`（203行、保留冻结源和完成标记）、`stability.csv`（112行，10/20/50/75/100/150/200 个累积共同 IDs）。每个样本的分母、有效时刻、分位数、SEM、bootstrap CI、协方差和 ID 均保留。ROOT 四树已逐行逐字段独立重开验证。

[图像目录](../results/05_muon_response/psi_pi_minus_common200_20261208/figures/)：11 张 PNG + 11 张 SVG、`figures.root` 的 11 个 TCanvas 与原生 TH1/TGraph 绘图对象；`plot_index.json` 解释来源。直方图默认显示至约99.5%范围，溢出数显示在图例，完整统计包含长尾；散点图和冻结源缺失检查保留全部数据。

| 图名（PNG/SVG 同名） | 物理意义 |
|---|---|
| particle_primary_charge | 每事例源初级数、收集电子数、电荷幅值及源数与收集电荷相关 |
| particle_case_response | 五个供电/分析范围的逐事例电荷、首达、重心、到达展宽 |
| particle_AB_correlations | 双面电荷、首达、重心的逐事例二维散点及 Wilson 非零收集 |
| particle_event_distributions | 五种电荷分布、双有效 A/B min/avg 时间分布、事例内 RMS |
| particle_native_times | 同共同样本各范围自己的有效时间分布、A−B 首达时间差 |
| particle_min_average_time | 双有效事例逐次比较 t_min 与 t_avg（首达、重心分别） |
| particle_cumulative_stability | 累积共同样本数的均值和样本标准差收敛状况；按 ID 有序但可能跳过超时 ID |
| particle_missing_source_bias | 冻结源中排除的重尾事例，非未完成响应推断 |
| particle_collected_arrivals_e0/e1/e202 | 指定实际 AB 事例的原生收集端点分布，默认只选最早两个共同 ID |

实际 203 补齐前后图尚不可生成。`--compare-to` + `--particle-comparison-only` 已使用实际历史范围0–1与0–10生成单张软件验收图（V/comparison_test_first11/figures），不是实际三长尾补齐结果。

## 5. 手动运行命令（本轮无实际生产）

**首先在 Ubuntu WSL shell 中运行以下初始化一次。** 已实际验证 root-config 和 PyROOT 都来自同一 hep_env 6.38.04；不要交叉 source ~/root 旧版本。

~~~bash
cd /home/thoriatong/workplace/B2BMM_Simulation
unset LD_LIBRARY_PATH PYTHONPATH ROOTSYS CMAKE_PREFIX_PATH
source /home/thoriatong/miniforge3/etc/profile.d/conda.sh
conda activate hep_env
export B2B_CONDA_ENV=hep_env
export GARFIELD_INSTALL=/home/thoriatong/garfieldpp/install
source /home/thoriatong/garfieldpp/install/share/Garfield/setupGarfield.sh
root-config --version
python -c 'import ROOT, sys; print(sys.executable, ROOT.gROOT.GetVersion(), ROOT.__file__)'

M=results/05_muon_response/campaigns/psi_pi_minus_2000_20261205/campaign.json
P=results/05_muon_response
PILOTS=("$P/psi_pi_minus_event0_A_20261205" "$P/psi_pi_minus_event0_B_20261205" "$P/psi_pi_minus_event0_AB_20261205")
OLD="$P/psi_pi_minus_common200_20261208"
~~~

### 查询当前进度

~~~bash
python scripts/campaign_status.py --manifest "$M" --pilot-runs "${PILOTS[@]}" --through-event 202 --deep-root
# 如只需快速进度，不做完整 ROOT/disk 复核：
python scripts/campaign_status.py --manifest "$M" --pilot-runs "${PILOTS[@]}" --through-event 202 --metadata-only --no-disk-walk
~~~

### 精确补算六个任务（用户手动执行）

预览（无生产）：

~~~bash
python scripts/run_particle_batches.py --manifest "$M" --resume --max-new 0 --attempt-timeout 28800 \
  --task 11:B --task 11:AB --task 151:A --task 151:AB --task 180:B --task 180:AB
~~~

正式执行：

~~~bash
python scripts/run_particle_batches.py --manifest "$M" --resume --execute --workers 3 --max-new 0 \
  --attempt-timeout 28800 \
  --task 11:B --task 11:AB --task 151:A --task 151:AB --task 180:B --task 180:AB
~~~

若再次超时，保留记录并依据实际状态精确指定失败 task，适当提高 `--attempt-timeout`；不要跳过该事件。环境初始化问题则先检查 `environment.json`、`pipeline.log`、`attempts.csv`，不靠增加 timeout 解决。以上无 --execute 的预览已实际选中恰好六项。

### 补齐后汇总 event 0–202 共 203 条连续共同事例

~~~bash
python scripts/campaign_status.py --manifest "$M" --pilot-runs "${PILOTS[@]}" --through-event 202 --deep-root
NEW="$P/psi_pi_minus_common203_$(date +%Y%m%d_%H%M%S)"
python analysis/phase02_particle_campaign.py --runs "${PILOTS[@]}" --campaign "$M" \
  --start-event 0 --first-contiguous 203 --compare-to "$OLD" --output "$NEW"
python analysis/physics_visualization.py particle --particle "$NEW" \
  --particle-example-events 0 1 11 151 180 --output "$NEW/figures"
~~~

如果仍有缺失 ID，`--first-contiguous 203` 必须退出非零且不写出伪结果（实际已验证当前会报告 [11,151,180]）。只想更新已完成共同集合时使用 `--through-event 202` 而不用 `--first-contiguous`。如果希望只画真实前后比较而非全部图，可用 `--particle-comparison-only`，输出必须是另一个新目录。

### 按严格连续范围继续生产

下列是用户手动运行示例，`--max-new 0` 指所选范围全部余项；若希望更小批，改成每批例如 30（10 条三工况，已接受任务不重复）。`--through-event` 是最大源 ID 而非目标成功计数，遇到失败需要再次查询并补算；完成 event 0 在 manifest 外，命令含 pilot 时完整范围 0–499/999/1999 对应 500/1000/2000。

~~~bash
# 500 条目标范围，建议先补完 0–202，再推进
python scripts/run_particle_batches.py --manifest "$M" --resume --execute --workers 6 --max-new 0 --through-event 499 --attempt-timeout 7200
python scripts/campaign_status.py --manifest "$M" --pilot-runs "${PILOTS[@]}" --through-event 499 --deep-root

# 后续 1000/2000
python scripts/run_particle_batches.py --manifest "$M" --resume --execute --workers 6 --max-new 0 --through-event 999 --attempt-timeout 7200
python scripts/run_particle_batches.py --manifest "$M" --resume --execute --workers 6 --max-new 0 --through-event 1999 --attempt-timeout 7200
~~~

当前仅预览实际检查得到 897/2397/5397 个尚未接受任务，均包括尚待补齐的六项。完成相应目标后使用统一统计入口（N 可设 100、200、500、1000、2000；未完全连续一定拒绝）：

~~~bash
N=500
OUT="$P/psi_pi_minus_contiguous_${N}_$(date +%Y%m%d_%H%M%S)"
python analysis/phase02_particle_campaign.py --runs "${PILOTS[@]}" --campaign "$M" --start-event 0 --first-contiguous "$N" --output "$OUT"
python analysis/physics_visualization.py particle --particle "$OUT" --particle-example-events 0 1 --output "$OUT/figures"
~~~

## 6. 代码改动与验收状态

| 文件 | 本次职责 |
|---|---|
| scripts/run_particle_batches.py | 精确范围、独立 attempt 超时、历史重试、锁、实际超时确认、安全停止 |
| scripts/campaign_validation.py | 共享实际场图/冻结源/供电/CSV/ROOT 数据验收 |
| scripts/campaign_status.py | 独立只读生产进度、失败/时间/磁盘及成本 |
| analysis/campaign_statistics.py | 事件级全样本、非参数分位数和可复现 bootstrap |
| analysis/phase02_particle_campaign.py | 当前/连续共同样本、供电匹配、缺失源偏差、累积稳定及前后比较 |
| analysis/physics_visualization.py | 统一事例级图表、选取端点、真实补算前后绘图 |
| tests/test_phase02_progress.py | mock 调度/重试/超时、真实短进程身份检测、锁、分母和范围的软件测试 |
| tests/campaign_delivery_check.py | 实际统计 ROOT 逐行与图对象回读 |
| README.md、docs/data_schema.md、docs/VALIDATION.md、results/README.md、本报告 | 用户命令、schema、数据导航和验证证据 |

| 项目 | 状态 | 执行证据 |
|---|---|---|
| Task1 调度与 timeout/精确范围 | VERIFIED (软件) | 单元测试 mock Popen 及 Bash 配置解析确认 28800；真实 manifest 只读预览精确六项、接受任务 0 新尝试；锁与 live worker 检测通过。**未实际执行下一次雪崩重试**。 |
| Task2 进度/完整性/成本 | VERIFIED | 603 actual ROOT，0 error；deep-root 原生端点收集数；新状态报告 |
| Task3 共 200 事例统计 | VERIFIED | 603 actual runs、200 共同 IDs、ROOT 全字段回读、配对协方差闭合、bootstrap 与缺失偏差 |
| Task3 补齐 203 /正式前 500+ | IMPLEMENTED/尚未执行 | 真实 2、11 连续范围软件检查通过；当前 203 被拒绝（缺3），需手动完成 |
| Task4 真实图表 | VERIFIED | 11 PNG+SVG、11 ROOT TCanvas 独立回读，实际 200 条；端点仅 0/1/202 |
| Task4 补算前后 | IMPLEMENTED/待物理数据 | 真实 2→11 已有事例验证路径和一张对照图，不是实际缺失结果 |
| Task5 历史固定种子及环境 | VERIFIED | Python unittest 35/35、回归自测2/2；旧16单电子/16034终点和 HEED 21簇29电子 CSV/ROOT 精确回归、扩展旧所有字段回归通过；未重跑或重编物理 C++，本轮没有物理核心修改 |
| 新生产六项 | DEFERRED（用户手动） | 0 个新生产任务启动；manifest 与备份 SHA 字节一致 |
| 实际几何/FEM、独立 Single MM | BLOCKED | 原始 3 mm ANSYS 全九文件哈希相同；缺同几何细化/真实模型 |
| Layer5/6 | DEFERRED | 无权重场、Ge 动态和电子学开发 |

证据：V/unittest_final.log、regression_after.log、extended_regression_after.json、environment_and_inputs_final.log、preview_{six,500,1000,2000,accepted_noop}.log、strict_range_reference.log、analysis_common200.log、figures_common200.log、delivery_readback.json、comparison_smoke.log、production_status_final.log。没有提交或推送 Git，保留用户尚未提交的更改及已有 run。
