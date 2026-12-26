# Reference 完整事例驱动用户指南（Garfield 读出与正离子）

本指南对应 xlab 项目中的 Reference mesh50 当前电子学链路。所有脚本和结果均限制在 `/data/home/tongsr/` 内，不替换既有建库引擎，不改动物理参数、场图、权重势或历史结果。新执行文件已组装在 `V/bin/`。旧手写电子学模型已归档，旧 `check0`、`check30` 仅保留为历史电子波形，旧 `src/micro.py` 已按用户要求删除。

```bash
cd /data/home/tongsr/workspace/B2BMM_Simulation || exit
D="$PWD/results/07_verification/mesh50_reference_20261225"
V="$PWD/results/07_verification/garfield_readout_20261226"
```

`V/bin/` 应包含 `primary_heed`、`muon_response`、`field_pairs`、`ion_sensor`、`shape_sensor`。

## 手动启动新样本

以下命令仅计算新事例，输出写入全新唯一目录，不覆盖之前结果。默认只跑 `fast` 模式，并包含必需的下游微观输运；`--tau-ns` 为成形时间，单位 ns，默认 50。

```bash
cd /data/home/tongsr/workspace/B2BMM_Simulation || exit
source scripts/setup_xlab.sh || exit
D="$PWD/results/07_verification/mesh50_reference_20261225"
V="$PWD/results/07_verification/garfield_readout_20261226"
export TMPDIR="$D/tmp" OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
OUT="$D/manual_$(date +%Y%m%d_%H%M%S)"
python3 "$D/src/run.py" --repo "$PWD" --bin-dir "$V/bin" --out "$OUT" \
  --events 1 --particle pi- --momentum-mev 350 --theta 0 --phi 45 \
  --seed 20261226 --tau-ns 50
```

- 默认 `fast`：初级电子漂移时间采样加单电子库响应，注入面下游电子做微观输运；随后计算正离子电流并做 Garfield 读出成形。
- `--full-only`：不做库抽样和快速法，全部事例按微观块输运，结果写入 `full/`；无需响应库。
- `--compare`：同一份初级事例同时计算 `fast` 与全微观，并生成 `comparison.csv`、`comparison.json`，比较效率、峰值、首达时间、20% CFD、上升时间及时间分辨等统计量；小样本或缺少配对行会给出警告。
- `--kinetic-mev` 与 `--momentum-mev` 二选一，已接入 `pi-`、`pi+`、`mu-`、`mu+`；`--theta`、`--phi` 以度输入；固定入口同时给 `--x-cm`、`--y-cm`；`--existing-primary` 复用已有 primary 目录，但须满足粒子、动量、角度、种子、事例数、入口及供电匹配条件。`--library` 默认指向 `results/08_response_library/mesh50_electron_v1`，`--jobs` 控制下游/微观块并行分组。
- 驱动拒绝已存在的输出目录，不自动续跑。正式生产仍由用户手动启动，运行前先用少量事例评估耗时和磁盘。

### 从源码重建执行文件

`D/src/build_all.sh` 仅在需要另建二进制目录时使用；目标目录必须尚不存在，且位于 `/data/home/tongsr/` 下。脚本会构建 `primary_heed`、`muon_response`、`field_pairs`、`ion_sensor`、`shape_sensor`。

```bash
cd /data/home/tongsr/workspace/B2BMM_Simulation || exit
D="$PWD/results/07_verification/mesh50_reference_20261225"
V="$PWD/results/07_verification/garfield_readout_20261226"
bash "$D/src/build_all.sh" "$PWD" "$V/new_bin"
```

## 当前物理链路

### 电子感应与正离子出生记录

- 微观块驱动 `muon_response` 保留原有电子感应 CSV：`csv/raw_signal.csv` 中的 `I_e_fC_per_ns` 仍由真实电子轨迹与权重势按 0.25 ns 分箱计算，沿用原 Reference 电子感应路径；离子列在原始 CSV 中为 `nan`，不直接使用。
- 新 `muon_response` 在各微观块目录额外写出 `csv/avalanche_ions.csv`，表头为 `event,x_cm,y_cm,z_cm,t_ns`，每行一个雪崩产生的正离子，`t_ns` 为绝对时间，`event` 为该次运行的全局事例编号。
- 快速法对 `L >= 0` 的漂移区初级电子从固定单电子响应库按侧别抽取电子感应波形，按抽样漂移时间和入射时间平移叠加，保留零收集响应；`L < 0` 的下游电子仍调用 `muon_response` 做真实微观输运。该响应库略去了初级电子从漂移区出生点漂移到 Mesh50 注入面之前的电子感应，快速法沿用这一近似。
- 驱动在快速法中对被抽中的库响应也读取其 `ion_births.csv.gz`，按同一 `shift_ns` 平移后作为该次响应的雪崩离子出生记录。

### 逐个正离子的离线输运与感应

`ion_sensor REPO N BIRTHS_CSV OUTPUT_BIN AUDIT_CSV` 对每个正离子独立调用 Garfield++ `AvalancheMC::DriftIon`，权重势 A/B/AB 不变，并以 Garfield `Sensor` 计算感应电流。

- `BIRTHS_CSV` 表头必须为 `event,x_cm,y_cm,z_cm,t_ns`；每行一个离子；事件号按 `0..N-1` 非递减；允许某个事件没有离子；`t_ns` 为绝对时间且位于 `[0, 800.125)` ns。
- 离子漂移步长 0.5 μm；迁移率采用 Garfield++ 安装目录下纯 Ar 中 Ar⁺ 的场依赖迁移率表 `IonMobility_Ar+_Ar.txt` 作为代理，并关闭离子扩散。该近似并非 Ar/CO₂/CF₄ 三元混合气的标定迁移率。
- `OUTPUT_BIN` 为无表头 little-endian float64，形状 `[N, 3, 3401]`，通道顺序 A、B、AB，量纲为 `I_ion` fC/ns；时间格中心从 -50 ns 到 800 ns，步长 0.25 ns。
- `AUDIT_CSV` 逐事件给出 `event`、`ions`（该事件实际漂移的离子数）、`timeouts`、窗内积分电荷、Ramo 终值积分、闭合差与 AB 一致性列。
- 驱动在两种模式下都把以下两类源合并后送入 `ion_sensor`，并在 `ion_sources.json` 分开计数：一是微观块 `avalanche_ions.csv` 或快速法库响应的离子出生记录（雪崩离子）；二是 HEED 漂移区正离子出生点近似，即对 `primary/csv/primary_electrons.csv` 中 `side` 为 A/B 且 `in_drift == 1` 的每个 HEED 初级电子，直接以其初始位置和出生时间作为一条正离子的起点。后一类是显式近似，不替代也不填补任何雪崩离子记录。

### 读出成形

`shape_sensor N TAU_NS INPUT_BIN OUTPUT_BIN` 读取与离子电流同形状的无表头 little-endian float64 电流（fC/ns，通道 A/B/AB），使用 Garfield++ 内置 `Sensor` 与 `Shaper`（一阶 unipolar CR-RC）逐事件卷积，输出无表头 little-endian float64 同形状正极性归一化波形。

- 成形传递函数为 $h(t) = (t/\tau)\exp(1-t/\tau)\Theta(t)$，峰值增益在 $t=\tau$ 处为 1，单位为归一化单位/fC；不是逐事件归一化，输出幅度随输入电荷线性缩放。
- 按项目符号约定，负极性输入感应电流翻转为正脉冲；输入为任意符号时保留符号并线性缩放。Garfield 卷积按输入电流的分箱宽度（0.25 ns）处理，读出驱动直接传入 `fC/ns`，不预先乘 `dt`。
- 电子电流、离子电流与总电流分别成形，`waveform = waveform_e + waveform_ion` 的线性叠加在输出前校验。

## 输出文件

- 输出根：`primary/` 存初级事例表；`fast/` 与旧结构相同，含 `fast_samples.csv`（逐初级电子漂移抽样及路由记录）、`fast_events.csv`、`downstream/events_*/csv/`（下游微观块，含 `raw_signal.csv`、`electron_transport.csv`、`avalanche_ions.csv` 等）、`ion_audit.csv`、`ion_sources.json`、`waves.npz`、`metrics.csv`、`summary.json`。
- `--full-only` 或 `--compare` 的微观块位于输出根与 `full/` 平级的 `micro/chunk_*/csv/`，不在 `full/` 内；`full/` 保存汇总后的 `waves.npz`、`metrics.csv`、`summary.json`、`ion_audit.csv`、`ion_sources.json`。`--compare` 另在输出根写 `comparison.csv` 与 `comparison.json`。
- `waves.npz` 中 `current`、`I_e_fC_per_ns`、`I_ion_fC_per_ns`、`I_total_fC_per_ns`、`waveform`、`waveform_e`、`waveform_ion` 的维度为事例 × 3 × 3401，通道顺序 A、B、AB，横轴 `t_ns`（-50 到 800 ns，0.25 ns 步长）。`current` 等于总电流 `I_total_fC_per_ns`；`waveform` 为总电流成形波形，`waveform_e`、`waveform_ion` 分别为电子与正离子分量；`I_ion_fC_per_ns` 来自 `ion_sensor`。16 点样本 `samples` 的形状为事例 × 3 × 16，横轴 `sample_t_ns`（相位 0，起点 -50 ns，25 ns 间隔）；另含 `counts` 与 `first`（无收集时为首达时间的 NaN）。
- `metrics.csv` 列含 `event`、`channel`、`collected`、`first_ns`、`peak`、`cfd20_ns`、`rise_ns`、`charge_fC`、`collection_proxy_fC`。`peak` 为正极性成形波形峰值（归一化单位）；`charge_fC` 为窗内总感应电流的有符号积分 $\sum I_{\text{total}}\Delta t$；`collection_proxy_fC` 为收集电子数乘基本电荷大小。三者定义不同，不能混用。零收集事例仍进入效率与时间有效比例的分母。
- `summary.json` 记录当前模型设置，包括电子加正离子、Garfield Sensor/Shaper、成形时间、窗口、迁移率代理、叠加校验以及不声明硬件探测效率的边界说明；`run.json` 记录驱动参数、输运模型、二进制与源码哈希及运行状态。

## 时间窗、截断与物理界限

- 时间窗中心为 -50 ns 到 800 ns，步长 0.25 ns，共 3401 格。`ion_sensor` 的 `Sensor` 窗起点为 -50.125 ns，离子漂移时间限为 800.25 ns；到达窗外或时间窗终止的离子会记录 `timeouts`。`shape_sensor` 的时间窗左边界同样为 -50.125 ns，首个时间箱中心为 -50 ns。窗外（早于 -50.125 ns 或不早于 800.125 ns）的感应电流、离子长拖尾及成形拖尾均被截断，`charge_fC` 只积分保存窗内的电流，不做尾部补偿或重新归一化。快速法平移叠加时若非零电荷落到保存时间窗外会报错。
- 几何、气体与供电沿用 Reference：3 mm 简化几何、直丝模型、AB 双侧激活、Mesh -760 V、漂移场 3500 V/cm、Ar/CO₂/CF₄ = 45/15/40、293.15 K、760 Torr、Penning 关闭；场图、工作场与权重势沿用既有输入。
- 未打开 H32、空间电荷、离子扩散、噪声、硬件阈值、ADC、饱和、动态 Ge/PCB 或实测前端响应；不声明硬件探测效率。正离子迁移率与 HEED 漂移区离子出生点均为近似，离子结果不等同于真实三元气体或真实 PCB 共同读出。所有既有物理界限保留。
- 逐离子离线输运的耗时随离子总数增长；微观块为每个离子保留出生记录并保存大量逐事件 CSV，`waves.npz` 保存稠密电流与波形，磁盘开销随事例数、初级电子数和雪崩离子数增长。大批量运行前先估算并规划分批与存储。

## 归档与旧结果

- 远端归档 `/data/home/tongsr/workspace/B2BMM_Simulation/archive/mesh50_pre_garfield_20261226` 冻结了引入 Garfield 读出和离子链路之前的旧手写电子学模型（`electronics_response.py`、`readout.py` 等）源码、二进制及改前固定种子基准。本地旧版说明在 `garfield-readout/legacy/windows_original/RUN.md`，对应旧读出版本镜像在 `garfield-readout/legacy/mesh50_pre_garfield_20261226`。
- `D/check0`、`D/check30` 是旧手写模型下的历史电子波形结果，不含正离子与新的 Garfield Sensor/Shaper 读出；仅用于历史对照，保持原样，不要覆盖或当作新链路验证结果。
- 旧 `src/micro.py` 已按用户要求删除，不再是当前驱动依赖；新驱动使用 `fast`、`transport`、`bank`、`ions`、`garfield_readout`、`compare` 等模块，新可执行文件统一位于 `V/bin/`。
