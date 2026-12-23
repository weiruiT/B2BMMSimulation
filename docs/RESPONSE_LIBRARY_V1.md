# Reference 响应抽样库 V1

[**当前 PILOT 数据包**](../results/08_response_library/reference_v1_pilot/manifest.json) · [正式 HEED 角度计划](../results/08_response_library/reference_v1_primary_plan.json) · [验收记录](../results/07_verification/response_library_v1/) · [结果整理方案](RESULTS_REORGANIZATION.md)

## 物理范围与现状

Reference 3 mm，AB 供电，Mesh −760 V，名义漂移场 3500 V/cm。气体 Ar/CO₂/CF₄ 45/15/40。固定漂移速度 0.010215790136879016 cm/ns。采用 480 条单电子增益记录（A、B 各 240，含零值），同源 ni 与 n_collected 关联。正离子为纯 Ar 迁移率的共同模板，电子为 B0 感应积分确定的快脉冲近似。成形采用理想 CR-RC，默认 τ=50 ns，25 ns 周期 16 点。每个粒子抽取一条 A/B 共同时钟 HEED 径迹。

已建成约 93 MB 的先导输入库，四组共四万条 HEED 原始配对径迹，离子模板采用已验证数值计算的六条低增益先导样本。状态 PILOT / PARTIAL。正式离子留出计算与新增角度库生产由用户手动启动。

| PID | 动量 MeV/c | θ 度 | φ 度 | 径迹 |
|---|---:|---:|---:|---:|
| pi- | 350 | 0 | 0 | 10000 |
| pi- | 350 | 30 | 45 | 10000 |
| mu- | 1000 | 0 | 0 | 10000 |
| mu- | 1000 | 30 | 45 | 10000 |

接口输入动量 MeV/c 而能量换算由调用方完成。θ 为相对负 z 的法线夹角，φ 为横向方位角。支持通过新 HEED 输入扩展 π⁻、π⁺、μ⁻、μ⁺ 与动量、角度的离散条件。法向入射的 φ 归一为 0。当前精确检索已入库条件，未验证角度、动量插值。任意角度新增样本需由 HEED 生成。不同气隙、HV、Ed 及 FEM 需另建库。

数据包结构为 manifest.json、gain.csv、ion_template.json、ion_metrics.csv 和每个 beam point 的 primary_NNN.npz。manifest 含所有文件哈希、软件源哈希、输入来源、物理条件及完成标识。NPZ 中 counts 的维度为 N×2×3（团簇数、初级电子数、漂移区电子数），offsets 长 2N+1，electrons 保存 cluster、electron、x/y/z_cm、creation_ns、depth_cm。runtime 无需读取原始 HEED CSV、电场或 Garfield++。保留原始 event ID，A/B 同事件配对。包可随源码迁移，所有内容按 manifest 校验。

## 完整 WSL 命令

### 初始化环境

```bash
cd ~/workplace/B2BMM_Simulation
unset LD_LIBRARY_PATH PYTHONPATH ROOTSYS CMAKE_PREFIX_PATH
source ~/miniforge3/etc/profile.d/conda.sh
conda activate hep_env
source ~/garfieldpp/install/share/Garfield/setupGarfield.sh
export GARFIELD_INSTALL=$HOME/garfieldpp/install B2B_CONDA_ENV=hep_env
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
V=results/07_verification
D=$V/ion_template_v1
E=$V/ar_ion_proxy_v1/engine
R=results/08_response_library
```

### 立即使用先导库

```bash
python analysis/response_library.py list "$R/reference_v1_pilot"

python analysis/response_library.py sample "$R/reference_v1_pilot" \
  --particle pi- --momentum-mev-c 350 --theta-deg 30 --phi-deg 45 \
  --events 1000 --seed 20261215 --output "$R/pi30_demo_$(date +%s)"

python analysis/response_library.py sample "$R/reference_v1_pilot" \
  --particle mu- --momentum-mev-c 1000 --theta-deg 0 \
  --events 1000 --seed 20261216 --output "$R/mu0_demo_$(date +%s)"
```

### 正式离子计算（手动启动）

原 32 条雪崩分层计划已建立，共 219465 个离子。16 训练、16 独立留出。原离线引擎已构建。重复执行下面的批次命令，已接受任务跳过。

```bash
python phase5/ion_template.py execute "$D/manual" "$E" --limit 8 --timeout 3600
find "$D/manual" -name receipt.json | wc -l

# 32 个 receipt.json 全部齐全后使用新的分析目录
python phase5/ion_template.py analyze "$D/manual" "$D/manual_study"
```

若引擎缺失或与源码不符，用 `bash phase5/prepare.sh "$V/ar_ion_rebuild_$(date +%s)"` 独立构建并调整 E。分析输出中 metrics.csv 提供逐雪崩误差，训练与留出可独立分析。完整计划通过数据完整性检查后建库状态为 HOLDOUT_ANALYZED，仍需根据留出误差和闭环粒子结果判定物理适用性。

### 新增角度的 HEED 计算（手动启动）

已生成默认计划 `$R/reference_v1_primary_plan.json`，在每种粒子中补充 θ = 15、30、45、60°，φ = 0、45°，去除已有的 30°/45°，总计14个新条件、140000条径迹。该入口仅进行独立 HEED 电离，使用已有 Reference 几何和气体配置。

```bash
python scripts/v1_primary_grid.py execute "$R/reference_v1_primary_plan.json" --limit 2 --timeout 1800
# 重复执行到计划全部接受
```

可生成不同的计划，包括指定动量和方向。避免重名；如果已有 run 中途失败，保留原始目录，使用新的前缀重做缺失点。

```bash
python scripts/v1_primary_grid.py plan \
  --output "$R/custom_primary_plan.json" --prefix v1_custom_primary \
  --theta-deg 10 20 40 50 --phi-deg 0 45 90 \
  --pion-mev-c 350 --muon-mev-c 1000 --events 10000
python scripts/v1_primary_grid.py execute "$R/custom_primary_plan.json" --limit 2
```

对于单一任意方向，亦可直接使用 B2B_RUN_ID、B2B_PRIMARY_PARTICLE、B2B_MOMENTUM_EV、B2B_THETA_DEG、B2B_PHI_DEG、B2B_EVENTS 环境变量调用 scripts/run_primary_heed.sh。新数据必须为 Reference 3 mm 双面气体，且使用均匀周期内入射位置；建库时用 `--primary-run RUN_ID` 逐个加入。

### 正式结果建库和运行

先确认离子计划及 HEED 计划完成。只使用已有四组 HEED 数据即可构建正式离子模板版本；增加 `--primary-plan` 将全部新角度加入。

```bash
python analysis/response_library.py build \
  --ion-template "$D/manual_study/template.json" \
  --primary-plan "$R/reference_v1_primary_plan.json" \
  --output "$R/reference_v1"

python analysis/response_library.py list "$R/reference_v1"
python analysis/response_library.py sample "$R/reference_v1" \
  --particle pi- --momentum-mev-c 350 --theta-deg 45 --phi-deg 0 \
  --events 10000 --seed 20261215 --output "$R/pi45_10000"

python tests/check_level1.py "$R/pi45_10000"
```

若要研究固定时钟相位，增加 `--phase-ns 5`。固定 HEED 径迹用 `--source-event 0`。自定义成形时间用 `--tau-ns 50`（ns）。每次选择新输出目录。输出沿用 Level 1 ROOT、CSV、Meta 和 TemplateCharge 格式。

## Python 抽样接口

```python
import sys
sys.path.insert(0, "analysis")
from response_library import ResponseLibrary

lib = ResponseLibrary("results/08_response_library/reference_v1_pilot")
d = lib.draw("pi-", 350, 30, 45, size=100, seed=1001, phase_ns=5)
print(d["amplitude_norm"].shape)   # (100, 3, 16), A/B/AB
print(d["t_ns"].shape)             # (100, 16)
print(d["n_collected"].shape)      # (100, 3)
```

返回 source_event、source_run、相位、采样时刻、幅度、收集电子数、离子数及超出离子训练范围的初级电子数。共享时钟适用于三路输出。不同独立调用使用不同种子，保持种子可复现。默认时钟相位均匀抽样，系统同步相位应由调用方提供。此接口为未来 LHCb 集成准备的数据契约，正式框架适配尚缺实际接口定义与电子学标定。

## 软件验收记录

- 已建包的四组共 40000 条 HEED 源径迹，包大小约 93 MB。π⁻ 正入射 1000 次固定种子抽样与此前离子模板结果的 electrons、events、samples、example、template_charge CSV 全部逐字节一致。
- 斜入射 π⁻ 和两种 μ⁻ 条件各运行 20 次验证输出。四组 ROOT 全量采样复核共 50880 个幅度值，最大绝对误差 1.71×10⁻¹³。Python 接口四组重复抽样、通道求和及缺失角度报错通过。
- 项目 Python 测试 67/67、Phase 5 11/11、历史单电子及 HEED 固定种子回归通过。正式新增角度计划和 32 条正离子计划 DEFERRED。
- 附加 θ=15°、φ=0° 的 π⁻ 和 μ⁻ 各 4 条独立 HEED 径迹作为轻量软件测试，实际编译、生成、电离表验收、计划导入及 V1 抽样全部成功。位于 04_primary_ionisation/v1_primary_smoke_000、001 与验收目录 angle_smoke_library，样本量仅供软件测试，主先导数据包保持原四组 10000 条输入。
