# 纯 Ar 迁移率近似与离线总感应电流

[单次注入图集](../results/07_verification/ar_ion_proxy_v1/figures/gallery.html) · [原始结果](../results/07_verification/ar_ion_proxy_v1/B/) · [数值复核](../results/07_verification/ar_ion_proxy_v1/comparison.json)

## 定义与限制

Reference 3 mm，AB 供电，Mesh −760 V，名义漂移场 3500 V/cm。电子仍使用 Ar/CO₂/CF₄ = 45/15/40，293.15 K，760 Torr。只近似雪崩产生的单价正离子。沿用原电子轨迹、雪崩电离出生表、ANSYS 工作场及理想整面阳极权重势。关闭离子扩散。不包含 HEED 初级正离子、附着后的负离子输运、离子种类变化、空间电荷、真实 Ge/PCB 或实测电子学。Level 1 的收集电荷抽样没有离子出生信息，不在其波形上添加此电流。

显式选择 `--argon` 后读取 Garfield++ 安装目录 `share/Garfield/Data/IonMobility_Ar+_Ar.txt`。文件注明为纯 Ar 中 Ar⁺ 的 300 K 数据，SHA256 为 f8611465d0a7157c698851c13bd9e5a1aad9366ffd0b3b7f780e53251a526cbe。表覆盖 0–9000 Td，未校准三元气体。[CERN DRD1 模拟练习第 11 页](https://garfieldpp.web.cern.ch/assets/DRD1%20School%20Lab%20Book-Simulation.pdf#page=11)也以纯 Ar 的 Ar⁺ 数据演示近似。其练习配方与本项目不同。

[offline.cc](../phase5/offline.cc) 在每次 IonVelocity 查询时以局部 |E| 查表。按本机 Garfield++ MediumGas::LoadMobility 的约定，r=(p/760 Torr)(273.15 K/T)，N=2.6867774×10¹⁹ r cm⁻³，E/N [Td]=10¹⁷ |E|/N。对约化迁移率 K₀ [cm²/(V s)] 作分段线性插值，μ=10⁻⁹ K₀/r [cm²/(V ns)]，v=μE。自定义插值避免在默认电场网格上再次插值速度。超表范围中止。该密度修正未描述温度引起的反应变化。

| 场强 V/cm | E/N (Td) | μ [cm²/(V s)] |
|---:|---:|---:|
| 3500 | 13.981 | 1.63494 |
| 76000 | 303.578 | 1.01572 |

对每个离子使用 AvalancheMC::DriftIon。从出生时刻起按每段 qΔφw 计算带符号感应电荷，按真实重叠时间分配到各格。用同一原生轨迹的 Sensor 信号、权重势起终点差进行积分复核。在同一时间格内计算 I总=I电子+I正离子。短窗中心 −50 至 800 ns，间隔 0.25 ns，积分边界 −50.125 至 800.125 ns。长窗仅跟踪离子。每次单电子注入只有一个 Sensor 事例，不按离子数平均。默认只抽查出生点，必须全量且全部完成才能输出联合信号。

## WSL 复现

以下命令只重放已审核的 B 面 event 0，不会启动微观雪崩。首次构建使用新目录，已有独立可执行文件可复用。原 p5.1 引擎仍可执行原模式。使用新 Ar 模式需当前版本独立构建。

```bash
set -e
cd ~/workplace/B2BMM_Simulation
unset LD_LIBRARY_PATH PYTHONPATH ROOTSYS CMAKE_PREFIX_PATH
source ~/miniforge3/etc/profile.d/conda.sh
conda activate hep_env
source ~/garfieldpp/install/share/Garfield/setupGarfield.sh
export GARFIELD_INSTALL=$HOME/garfieldpp/install B2B_CONDA_ENV=hep_env
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
V=results/07_verification
P=$V/phase5_v1
D=$V/ar_ion_proxy_$(date +%Y%m%d_%H%M%S)
mkdir "$D"
bash phase5/prepare.sh "$D/engine"
python phase5/offline.py "$D/engine" "$D/B" --argon --audit "$P/audit" --side B --all-births --timeout 900
python phase5/plot_argon.py "$D/B" "$D/figures"
python3 /mnt/c/Users/Administrator/.codex/tools/LocalGallery/gallery.py "$D/figures" --only electron_ion.png
# 可选细步长复核
python phase5/offline.py "$D/engine" "$D/Bfine" --argon --audit "$P/audit" --side B --all-births --timeout 900 --fine
python phase5/check_argon.py "$D/B" "$D/Bfine" "$D/comparison.json"
```

`--audit` 仅对应各侧第一个已匹配历史。A 面有 24713 个出生点，本次未运行。另可用 `--attempt` 指向通过 Phase 5 验收的一次注入目录。两种来源互斥。不得把不同注入的 A 和 B 拼成共同粒子事例。超时或未完成时保留诊断文件，新尝试另选目录。分析前检查 results.json 中 complete、full_history 及 ROOT 回读记录。

## 结果与验收

在 results/07_verification/ar_ion_proxy_v1 执行上述构建、B、Bfine 和图表比较。历史源 phase2_refpilot_1796377938，B 面 seed 20261203，与 readout_smoke 的 B 面电子信号经原始字段和全部子代起点多重集合配对。以下为这一条单电子注入在 AB 联合权重电极上的结果，A 电极贡献为零。

| 窗内模型 | 有符号积分 fC | 50 ns 成形峰值，归一化 | 峰时 ns | 连续 CFD20 ns |
|---|---:|---:|---:|---:|
| 电子 | −0.03009849 | 0.03010 | 65.50 | 19.411 |
| 正离子近似 | −0.28576224 | 0.21896 | 155.50 | 48.627 |
| 电子与正离子之和 | −0.31586073 | 0.23312 | 152.75 | 37.963 |

窗口外剩余离子净电荷 −4.9253×10⁻⁵ fC。原电子终点中 1930 个收集，47 个附着，附着后负离子的后续运动未计算。感应积分与收集电荷代理不要求相等。各波形按自己的峰值定义 20% 阈值，时间差是单事例时刻偏移，不能解释为时间分辨率变化。表中的电子和离子峰值发生在不同时刻。

- **VERIFIED** 本次 1976/1976 条离子轨迹完成，实际场范围 0.886–526.270 Td。长窗端点积分 −0.2858114963 fC 与原生 Sensor 一致。独立 ROOT 逐格回读及卷积复核通过。步长 0.5→0.25 μm，长窗间隔 2.5→1.25 ns，短窗不变。两个离线进程分别耗时 69.98 s 与 125.67 s（含场加载）。短窗离子电荷差 −8.42×10⁻⁷ fC，CFD20 差 +1.804 ps。
- **PARTIAL** 穿越网丝外包络上游 0.2 mm 统计面的离子数从 45 变为 43，两个终点的推断边界改变。数值敏感性和单次雪崩内相关性限制回流分析。没有证明网格收敛或给出总体回流率。
- **VERIFIED** CTest 2/2，项目 Python 65/65，Phase 5 Python 9/9。初次测试的临时文件名冲突已修正，复测记录 tests2.log。历史固定种子单电子与 HEED 回归通过，旧 TEST_ONLY B 面短窗输出逐字节一致。
- **BLOCKED** 真实三元气体中的有效迁移率、扩散及离子转化仍需独立数据。**DEFERRED** 共同粒子大样本、真实 PCB 和前端响应。
