# Level 1 快速模拟与读出示例

2026-12-15，Reference 3 mm，AB 供电，Mesh −760 V，名义漂移场 3500 V/cm。气体为 Ar/CO₂/CF₄ 45/15/40，293.15 K，760 Torr，Penning 关闭。工作范围为收集电荷代理和理想 CR-RC 读出。软件复现 **VERIFIED**，与微观输运的物理等效性 **PARTIAL**。本次没有新增微观雪崩生产任务。

[固定径迹图](../results/07_verification/level1_20261215/fixed_track/level1.png) · [结果目录](../results/07_verification/level1_20261215/) · [单电子抽样](../analysis/level1.py) · [输入校验](../analysis/level1_inputs.py)

## 运行

WSL 中使用现有 Miniforge hep_env，脚本只在子进程清除混合 ROOT 路径。默认抽样 π⁻ 正入射 1000 次，种子 20261215，成形时间 50 ns，时钟相位独立均匀。输出目录必须为新路径。已有文件受到保护。

```bash
cd ~/workplace/B2BMM_Simulation
R="results/07_verification/level1_$(date +%Y%m%d_%H%M%S)"
bash scripts/run_level1.sh --beam pi0 --events 1000 --output "$R/pi0"
bash scripts/run_level1.sh --beam pi0 --events 4 --source-event 0 --phase-ns 0 --output "$R/fixed"
# 以下三项分别绘制前四次抽样、回读所有采样值、执行解析测试
unset LD_LIBRARY_PATH PYTHONPATH ROOTSYS CMAKE_PREFIX_PATH
source ~/miniforge3/etc/profile.d/conda.sh
conda activate hep_env
python analysis/plot_level1.py "$R/fixed" "$R/figures"
python tests/check_level1.py "$R/pi0" "$R/fixed"
python tests/test_level1.py
```

可用 `--tau-ns`、`--phase-ns`、`--seed` 控制成形时间、公共时钟相位及抽样随机种子。相位范围为 [0,25) ns。固定时钟和 HEED ID 时，同一运行中每次仍独立抽增益。保持种子及输入序列不变而单独改变相位或成形时间，电离和增益不变。默认事件 ID 是本次抽样序号，从 0 开始。源事件可重复。

| --beam | 粒子与动量 | θ / φ | HEED 输入目录，位于 results/04_primary_ionisation |
|---|---|---|---|
| pi0 | π⁻ 350 MeV/c | 0° / 0° | psi_pi_minus_ab3_20261205 |
| pi30 | π⁻ 350 MeV/c | 30° / 45° | psi_pi_minus_ab3_angle30_20261205 |
| mu0 | μ⁻ 1 GeV/c | 0° / 0° | phase2_primary_ab3_1796377612 |
| mu30 | μ⁻ 1 GeV/c | 30° / 45° | phase2_primary_angled_1796377612 |

旧 μ 子记录没有 particle 列。两套旧可执行文件 SHA256 相同且以 muon 标识，当前本机 Garfield++ Source/Track.cc 第 53–57 行将 muon 映射到 μ⁻。元数据中以 legacy_muon 单列此推断。每个输入有 10000 条 HEED 径迹，角度相对于朝向负 z 的法线，未插值。两侧为同一入射直线与时钟，沿用忽略固体内部相互作用的气体分段近似。

## 物理过程

1. `load_reference` 核对气体、几何、工作场及增益来源。只读历史结果。采用已通过项目验收的场图回执，不调用场解算或 Garfield++。合并增益 CSV 有固定 SHA256。运行时记录 HEED 和气体表等输入哈希。
2. `schedule` 从同一 HEED 事例同时抽 A 和 B，有放回。四条随机流依次用于径迹、时钟、A 增益、B 增益。两面增益独立抽取。旧增益批次中的镜像对存在相关性，有限库的统计误差仍需单独评估。
3. `load_tracks` 保留最终电导电子的生成坐标和时间，按 in_drift 选择，核对侧面和计数。深度 u=s(z−z_outer)，A、B 的 s 为 +1、−1，z_outer 为 ±0.1123 cm。零电离和零收集事例仍保留。
4. `draw_side` 取历史 Magboltz 表 3500 V/cm 行的速度 0.010215790136879016 cm/ns，使用 tᵢ=t_HEED+uᵢ/v。整个漂移区延伸至网丝外包络，包括近网区。忽略扩散、网附近非均匀场和后续输运延迟。tᵢ 是代理脉冲时间，不能解释为实际到达阳极的时刻。
5. 每个输入电子从同侧 240 条中点注入记录有放回抽一个 n_collected。A、B 分别含 47、51 个零值。该有效增益已包含中点到阳极的所有损失，不再额外扣除附着或 Mesh 损失。深度、横向位置与增益之间的相关性暂忽略。收集电荷幅值为 Gᵢ × 1.602176634×10⁻⁴ fC。零收集在此代理中贡献为零。
6. `pulse` 计算 V(t)=Σ |Qᵢ| h(t−tᵢ)，其中 h(s)=(s/τ)exp(1−s/τ) 对 s≥0 有效，负延迟为零。单位电荷 1 fC 的孤立脉冲峰值为 1 归一化单位。A 和 B 线性叠加，三路使用同一个时钟。采样时刻 −50+φ+25k ns，k=0…15。直接计算精确时刻的幅度。另在 −50 至 800 ns、步长 0.25 ns 的稠密波形上用原有 20% CFD 算法做线性插值，CFD 时间不由 16 个采样点拟合。检查 cfd_status，成形时间过长可导致峰值截断。
7. `observables` 分别保存全部电子等权时间、非零响应初级电子等权时间、电荷加权时间。后两者减前一项得到 loss_shift_ns 和 gain_shift_ns。第一项加两项偏移等于最终重心。三项的协方差矩阵保存在 Summary，仅使用重心有效的共同集合。非零收集率分母为所有抽样，缺失时间在 CSV/ROOT 用 NaN，汇总缺失值为 JSON null。

## 输出与复查

每次运行包含 level1.root、同名内容的 CSV、metadata.json、summary.json、readback.json、status.json。只使用 status 为 completed 的输出。

| ROOT 对象 | CSV 或 JSON | 一行对应的内容 |
|---|---|---|
| Metadata / Summary | metadata.json / summary.json | 配置、来源、种子、SHA256、统计量、非零率与 Wilson 95% 区间 |
| ElectronDraws | electrons.csv | 一个漂移区初级电子。由 source_event、side、cluster、electron 追溯 HEED，由 gain_run、side、gain_event 追溯增益 |
| Events | events.csv | 每次抽样各有 A、B、AB 三行。n_primary 含全部 HEED 电导电子，n_inside 为进入模型的电子，n_positive 为非零响应的初级电子，n_collected 为最终收集数。AB 为双侧联合，三行均为 AB 供电 |
| Samples | samples.csv | 一个时钟采样点和 A、B、AB 幅度，每次 16 行 |
| ExampleWaveform | example.csv | 本次抽样序号 0 的稠密三路波形。其余波形可由 ElectronDraws 重建 |

## 真实输入的运行记录

[验收目录](../results/07_verification/level1_20261215/) 内 pilot 固定 π⁻ 事例 0，repeat 和 launcher 为复现。pi0、pi30、mu0、mu30 各运行 1000 次，均使用默认种子和相位分布。每组抽中 950 个不同源 ID。各组使用相同随机序列，差异检验需考虑相应相关性。以下仅列 AB。均值误差为固定输入库条件下抽样标准误，标准差采用 n−1 分母。

| 输入 | 平均漂移区电子数 | 平均电荷幅值 ± SEM (fC) | 中位电荷 (fC) | 重心标准差 (ns) | CFD20 标准差 (ns) |
|---|---:|---:|---:|---:|---:|
| pi0 | 58.06 | 56.46 ± 1.78 | 42.04 | 3.552 | 4.206 |
| pi30 | 68.08 | 66.21 ± 1.75 | 50.84 | 3.401 | 4.081 |
| mu0 | 60.13 | 58.48 ± 1.89 | 44.57 | 3.454 | 4.174 |
| mu30 | 68.66 | 66.78 ± 2.11 | 52.51 | 3.267 | 3.923 |

四组各有 1000/1000 条非零 AB 记录，无触发阈值。pi0 同一组事例的等权、保留非零后等权和最终电荷加权的时间标准差分别为 3.332、3.377、3.552 ns。三者相关，不能用标准差直接相减解释独立贡献。A/B 增益库有限，平均增益不同可能引入表观侧面差异。

- 软件验收 **VERIFIED**。修改前后 tests/regression.py 历史固定种子单电子与 HEED 数据回读通过。Python unittest 共 65 项通过，其中 6 项 Level 1 解析及边界测试。固定事例重复运行及脚本入口的四个 CSV 和 summary.json 逐字节一致。拒绝覆盖已存在路径。见 baseline.log、after.log、tests.log、no_overwrite.log。
- [全量 ROOT 复查](../results/07_verification/level1_20261215/full_check.log) **VERIFIED**。tests/check_level1.py 独立核对抽样增益、时间重心与三路采样。四组共 254928 个漂移区电子、192000 个幅度值，最大绝对差 4.55×10⁻¹³ 归一化单位。pilot 另查 80 个电子、192 个幅度值。
- 物理验收 **PARTIAL**。尚未用完整微观事例验证分布等效性。忽略单次雪崩内部展宽、真实感应电流、正离子慢尾、空间电荷、Ge/PCB 和电子学噪声、饱和、ADC。以上数值仅描述 Level 1 条件抽样，不能用作真实探测器时间分辨率或实测效率。
