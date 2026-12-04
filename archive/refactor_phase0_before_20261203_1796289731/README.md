# B2B Micromegas 模拟

项目使用 ANSYS SOLID123 基底场合成指定工作电势。Garfield++ 支持固定位置注入单电子，也支持用 HEED 在同一入射径迹的 A、B 段生成电离簇，再模拟电子漂移与雪崩。事件数据保存为 CSV 和 ROOT TTree。

## 在 Ubuntu WSL 中运行

运行脚本会探测 Python、ROOT/PyROOT 和 Garfield++，并自动调用 CMake 编译。本机验证环境为 Conda `hep_env`，ROOT 与 PyROOT 均为 6.38.04，Garfield++ CMake 包为 0.3，安装在 `~/garfieldpp/install`。

```bash
cd ~/workplace/B2BMM_Simulation
bash scripts/run_validation.sh
```

默认从每面漂移区中点注入 100 个单电子。每次运行在 `results/<run_id>/` 下保存工作点场图、输入和源码哈希、探针、事件、电子端点、统计、ROOT 文件与日志。运行成功时 `run_status.json` 写入 `completed`，失败时记录退出码及失败阶段。完整验收条目见 [校验说明](docs/VALIDATION.md)。

| 环境变量 | 用途 |
|---|---|
| `B2B_EVENTS` | 每面的初始电子数，默认 `100` |
| `B2B_START_MODE` | `mid_drift` 为默认模式，距丝网外表面 1.5 mm。`drift` 从阴极内侧 10 μm 发射，`mesh` 从丝网外表面上方 50 μm 发射 |
| `B2B_BASIS` | 指定基场目录。默认优先使用项目中的 `field/maps/B2B_3mm`，其次使用 `/mnt/f/ANSYScleanWork/B2B_MM/fieldmaps/B2B_3mm` |
| `B2B_RUN_ID` | 为本次运行指定尚未使用的输出目录名。省略时由时间和进程号生成名称 |
| `B2B_TIMEOUT` | 单面雪崩程序的超时秒数，默认 `900` |
| `B2B_HV_A`、`B2B_HV_B` | 两面的正值放大电压，单位 V，默认 `650` 和 `700` |
| `B2B_ED_A`、`B2B_ED_B` | 两面的名义漂移场强，单位 V/cm，默认 `3500` 和 `1000` |
| `B2B_CONDA_ENV`、`GARFIELD_INSTALL` | 覆盖 Conda 环境与 Garfield++ 安装位置的自动选择 |
| `B2B_SKIP_CONDA` | 已手动配置运行环境时，可设为 `1` |

```bash
B2B_EVENTS=10 B2B_START_MODE=mesh bash scripts/run_validation.sh
```

## 3 mm 几何和验证工作点

| 量 | A 面 | B 面 |
|---|---:|---:|
| 坐标侧 | +z | −z |
| 漂移间隙 | 3 mm | 3 mm |
| 放大间隙 | 0.1 mm | 0.1 mm |
| 阳极电势 | 0 V | 0 V |
| 丝网电势 | −650 V | −700 V |
| 名义漂移场强 | 3500 V/cm | 1000 V/cm |
| 阴极电势 | −1700 V | −1000 V |

PCB 厚 2 mm。丝网为同高度正交圆柱的布尔并，325 目，周期为 \(25.4/325=0.078153846\) mm，丝径为 0.023 mm。放大间隙从阳极量到丝网最近表面。ANSYS 坐标使用 mm，Garfield++ 使用 cm、ns、V、V/cm。

微观输运沿用项目的 Ar/CO₂/CF₄ = 45/15/40 配比，温压设为 293.15 K 和 760 Torr，关闭 Penning 转移。温压为验证设定。初始位置在一个丝网周期内均匀抽样，初始能量为 0.1 eV。注入位置和 Garfield++ 碰撞分别使用可复现的随机序列，种子随运行参数保留。

## 基底场与目录

ANSYS 导出文件位于 `F:\ANSYScleanWork\B2B_MM\fieldmaps\B2B_3mm`。项目通过 `field/maps/B2B_3mm` 符号链接读取该目录。合成要求 `ELIST.lis`、`NLIST.lis`、`MPLIST.lis`、`geometry.txt` 及四个 `PHI_*.lis`，启用 `--verify` 还需要 `DIRECT_CHECK.lis`。改动探测器几何后需重新导出整套文件。

| 路径 | 内容 |
|---|---|
| `field/B2B_MM_basis.mac` | 当前几何、四组基底场与直接解的 APDL 宏 |
| `field/compose_field.py` | 节点、单元和电极审计，电势合成及直接解校验 |
| `field/cases/AB_HV760_Ed3500/` | 已保存的双面 760 V、3500 V/cm 工作点 |
| `src/Simulation.hh` | 共用几何加载、单位换算、气体和场图设置 |
| `src/check_field.cc` | Garfield++ 场图采样与验收 |
| `src/single_electron.cc` | 固定位置注入单电子、雪崩与端点输出 |
| `src/heed_track.cc` | 同一入射径迹的 A/B 电离簇与微观漂移、雪崩 |
| `analysis/summarize.py` | CSV 交叉核对、收集和时间统计、ROOT 导出 |
| `analysis/plot_validation.py` | 用 PyROOT 绘制阳极收集数和条件首次到达时间分布 |
| `analysis/summarize_heed.py` | 核对 HEED 电离簇、电子、A/B 事件配对与时间，生成统计和配对 ROOT 树 |
| `scripts/run_validation.sh`、`scripts/run_heed_validation.sh` | 单电子和 HEED 两个运行入口 |
| `scripts/run_common.sh`、`scripts/probe_environment.py` | 两个入口共用的环境探测、场图合成、编译与场图检查 |
| `results/<run_id>/` | 每批运行的电势快照、参数、CSV、ROOT 和日志 |
| `archive/` | 历史工作点、工程备份、旧构建目录和迁移脚本 |

单独生成一个工作点时，`--verify` 仍用 APDL 的 650/3500/700/1000 工作点核对四个基场。每面的叠加系数为放大电压 `HV` 和漂移压差 `Ed * drift_mm / 10`。`--audit` 检查网格、电极和电势覆盖。

```bash
python3 field/compose_field.py --basis field/maps/B2B_3mm \
  --output field/cases/manual_validation \
  --hv-a 650 --ed-a 3500 --hv-b 700 --ed-b 1000 --verify --audit
```

## 如何解释输出

统计在所有注入事件上计算阳极收集概率及 Wilson 95% 区间、Garfield++ 雪崩电子数 `ne` 的均值和平均收集电子数，零收集事件仍进入分母。首次到达时间只统计有阳极收集的事件，报告均值和样本标准差。

阳极收集要求终止状态为 `-5` 且终点距该面阳极小于 2 μm。`summary.json` 还用同一批轨迹重新统计 0.1、1、2 和 5 μm 容差。当前几何使用理想接地阳极，这批结果描述该静电场内的单电子行为。

在启用 PyROOT 的环境中可绘制已有批次。将 `RUN_ID` 替换为实际目录名。

```bash
python analysis/plot_validation.py results/RUN_ID results/RUN_ID/distributions.png
```

## 用 HEED 模拟原初电离

```bash
# 快速查看电离簇的深度和电子多重性
B2B_HEED_MODE=ionization B2B_EVENTS=64 bash scripts/run_heed_validation.sh

# 电离簇 → 电子漂移 → 雪崩和阳极收集
B2B_HEED_MODE=avalanche B2B_EVENTS=2 bash scripts/run_heed_validation.sh
```

默认验证轨迹为动量 1 GeV/c 的 μ⁻，从 A 面沿 −z 正入射。用 `B2B_PARTICLE`、`B2B_MOMENTUM_EV`（单位 eV/c）和 `B2B_HEED_SEED` 可改变粒子、动量和种子。默认运行 4 条径迹。每条轨迹的 A/B 共用事件编号和横向入射坐标。程序在两个漂移气体区分别生成电离簇，并让 B 段的入射时刻包含从 A 段入口飞来的时间。PCB 和丝网只计几何飞行距离，模型把原初电离限制在两个漂移区。

`heed_clusters.csv` 保存电离簇位置、时间、转移能量和电子数。`heed_electrons.csv` 保存各个 HEED 电子的实际出发点和时间，完整模式还记录该电子引发的收集结果。`heed_events.csv` 每个事件有 A/B 两行，保留零簇和零收集事件。`heed_summary.json` 是统计结果，`root/heed.root` 中的 `heed_paired` 树每条入射径迹占一行。

完整模式沿用同一 ANSYS 电场和阳极判据。阳极首次到达时间描述载流子输运。与 PSI 读出定时比较还需要实际入射粒子与动量、权重场、感应电流和 APV25 波形处理。

## 接口参考

- [Garfield++ 用户指南](https://garfieldpp.web.cern.ch/doxygen/UserGuide.pdf)
- [Garfield++ CMake 与 API 手册](https://garfieldpp.web.cern.ch/doxygen/Garfield_Manual.pdf)
