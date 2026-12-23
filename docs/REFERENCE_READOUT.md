# Reference 电子感应与波形抽样 • 2026-12-13

## 场图选择

本轮冻结 H32 开发。保留所有原始场图和既有求解目录，不将未验收电场用于正式输运。原平移场的气体接缝超差为 162/1048。镜面模型报告见 [M1/M2](H32_MIRROR_20261212.md)，后续数值直接读取独立工程的 [M3](../results/07_verification/h32_mirror_20261212/checkout/results/01_field_validation/mirror_m3/csv/woven_periodicity_validation.json) 与 [M3c](../results/07_verification/h32_mirror_20261212/checkout/results/01_field_validation/mirror_m3c/csv/woven_periodicity_validation.json)。镜面模型使用相同的 1476 对气体探针。

|镜面版本|超差对数|最大跳变 V/cm|最大局部相对跳变|
|---|---:|---:|---:|
|M1|585|13912.69|43.24%|
|M2|448|11736.39|22.89%|
|M3|32|948.80|22.66%|
|M3c|25|1033.16|23.81%|

M3c 的 2304 组反射、1152 组平移检查通过。镜面单侧外推仍未通过 1 V/cm 加局部场强 1% 的判据。超差计数、最大绝对跳变、最大相对跳变随模型变化不同，无法据此估计增益偏差。M4 检查时仅见部分导出，未见完整验收。复启条件为同一网格的整套场图、直接解、接缝及独立网格误差核验，随后再做小样本输运比较。

## 读出模型与文件

Reference 使用直丝简化模型，节距 78.154 μm，丝径 23 μm，放大间隙 100 μm，漂移间隙 3 mm。两面均为阳极 0 V、Mesh −760 V、阴极 −1810 V。Ar/CO₂/CF₄ 45/15/40，293.15 K，760 Torr，Penning 关闭。整面理想等势阳极，忽略空间电荷及雪崩之间的相互作用。

1. [准备独立源码](../scripts/prepare_reference_signal.sh) 复制必要源码，仅在新目录内应用 [输运接入差异](../signal/reference_signal.patch)。原生产程序继续使用原来的哈希验证。信号实现来自 [Iteration 3](ITERATION_3_SIGNAL_REPORT.md) 的独立副本。
2. [权重势](../field/compose_weighting.py) 与工作场分开。[信号入口](../signal/run_induced_signal.sh) 检查 Reference 基底和已验收的权重势哈希。[InducedSignal](../signal/InducedSignal.hh) 累积轨迹上的电子感应电流，按本项目符号验证每个电极的 ∫Iₑ dt = Σ qₑ Δφw。每条入射粒子的所有初级电子共用一次 Sensor 计数。历史端点只能构造收集代理，不能据此反演完整感应电流。
3. [读出分析](../analysis/iteration3_signal.py) 核对原始电流积分、收集数、A+B 与联合电极的一致性。离子未启用时离子与总电流为 NaN。时轴 −50 到 800 ns，每格 0.25 ns。使用 [理想 CR-RC](../analysis/electronics_response.py) 脉冲核 h(t) = (t/τ) exp(1−t/τ) Θ(t)，电子输入为负，输出为 −Σ Iₑ(tⱼ) Δt h(t−tⱼ)。默认 τ=50 ns，单位电荷峰值响应 1 归一化单位/fC。连续波形做 20% CFD，25 ns 等间隔取 16 点后拟合单冲激模板。首样点为 −50 ns 加相位。缺少正离子、动态 Ge、PCB、实测噪声、ADC 与饱和响应。
4. [事件波形库](../analysis/reference_waveforms.py) 按共同 ID 保存 A/B 双侧电流、初级与收集电子数、条件及来源。整对有放回抽样，改变时钟相位或成形时间时重算波形。仅支持建库时的粒子、动量和方向。每个库绑定一套供电及气体条件。抽样返回源 ID、采样时间 ns、幅度数组，维度分别为 N、N×16、N×3×16，通道顺序 A、B、AB，均为双面供电。
5. [单电子深度响应](../analysis/depth_response.py) 按侧面和距外包络的局部正深度 cm 分类。仅对已有深度抽取整条电流，包括无收集事件，按创建时刻 ns 平移，按时间格重叠比例分配电荷，再叠加、成形和采样。边界截断或未覆盖深度直接报错。当前横向相位已边缘化，不适用于研究沿同一径迹的网孔相位关联。

## 回放与试用

在 WSL 项目根目录运行，仅回放现有数据，不启动粒子输运。

```bash
unset LD_LIBRARY_PATH PYTHONPATH ROOTSYS CMAKE_PREFIX_PATH
export PATH="$HOME/miniforge3/envs/hep_env/bin:$PATH"
out=results/05_muon_response/replay_$(date +%Y%m%d_%H%M%S)
bash scripts/replay_reference_readout.sh "$out"
python analysis/reference_waveforms.py draw "$out/pilot.npz" --output "$out/fixed" \
  --particle pi- --momentum 350 --theta 0 --phi 0 --tau 50 --phase 0 --draws 8 --seed 42
```

[本次目录](../results/05_muon_response/reference_electron_readout_20261213/) 中，pilot.npz、reference_waveforms.py、electronics_response.py 和 SHA256SUMS 可一起复制到装有 NumPy 的环境。进入该目录后运行以下 Python 代码，无需 ROOT 或 Garfield++。

```python
from reference_waveforms import ReferenceLibrary
bank = ReferenceLibrary("pilot.npz")
print(bank.meta["conditions"])
ids, times_ns, amplitudes = bank.draw("pi-", 350, 0, 0, size=8, seed=42)
```

[原始读出 ROOT](../results/05_muon_response/reference_electron_readout_20261213/particles/signals.root) 含 RawSignals、ElectronicsWaveforms、ElectronicsSamples、Timing、Metadata 和 TimingSummary。[抽样 ROOT](../results/05_muon_response/reference_electron_readout_20261213/draws/samples.root) 的 Samples 包含 draw、source_event、sample、t_ns、A_norm、B_norm、AB_norm。随机相位均匀分布于 [0,25) ns，同一对 A/B 共用时钟。32 次抽样只有 3 条不同的入射粒子历史。

## 验收证据及边界

- VERIFIED 软件回放。π⁻ 350 MeV/c 正入射的事例 431、1059、5464 共 37 个初级电子。431 和 5464 使用原生路径，1059 使用时间格内缩并路径。与历史零相位样本对比，3×3×16 个电子感应采样值最大绝对差 2.22×10⁻¹⁶。详见 [回放校验](../results/05_muon_response/reference_electron_readout_20261213/replay.json)。三条事例按低初级电子数选择，不能估计总体效率、尾部或时间分辨率。
- VERIFIED 软件测试。新增 A、B 每侧各一次独立的 1.5 mm 深度注入，收集 24106、1930 个电子，感应电荷 −0.385749、−0.0300985 fC。独立注入相加仅检验线性，最大样点差 1.11×10⁻¹⁶。[验收目录](../results/07_verification/reference_readout_20261213/) 下有 single.log、build.log、single_analysis/、depth_replay.json。旧的 16 条单电子诊断使用其他工作电压，未混入。固定种子历史回归、CTest 1/1、Python 59/59 通过。保留原 PlaneObservation 缺失初始化编译警告。
- PARTIAL 物理抽样库。现有三个粒子模板与两个单电子接口检验，未完成独立粒子分布验证。禁用跨工作点、跨深度外推。正离子感应因混合气迁移率输入缺失而 BLOCKED。
- 后续先分批取得覆盖漂移深度和横向相位的联合电流核，保留零增益、极端电荷和时间相关性。接入独立 HEED 的同一入射粒子电离团簇及电导电子，保留 A/B 几何与共同时间。留出未参与建库的完整微观事例，比较电荷、无收集概率、双侧相关性、逐样点协方差、CFD 和拟合时间及尾部分位数。通过后再扩充 PID、动量、角度并适配 LHCb 软件接口。

## 复现轻量单电子检验

下列命令仅用于手动复现，每侧一次注入。权重势目录需存在并通过独立验收。完整粒子微观生产仍由使用者手动启动。

```bash
set -e
unset LD_LIBRARY_PATH PYTHONPATH ROOTSYS CMAKE_PREFIX_PATH
export PATH="$HOME/miniforge3/envs/hep_env/bin:$PATH"
export B2B_CONDA_ENV=hep_env GARFIELD_INSTALL="$HOME/garfieldpp/install"
v="$PWD/results/07_verification/iteration3_signal_20261210"
export B2B_WEIGHTING_RUN="$v/weighting"
export B2B_HV_A=760 B2B_HV_B=760 B2B_ED_A=3500 B2B_ED_B=3500 B2B_ACTIVE_SIDES=AB
export B2B_SIGNAL_ENGINE=binned
d="$PWD/results/07_verification/reference_test_$(date +%Y%m%d_%H%M%S)"
mkdir "$d"
bash scripts/prepare_reference_signal.sh "$d/engine"
(cd "$d/engine" && B2B_RUN_ID=readout_smoke B2B_EVENTS=1 B2B_TIMEOUT=300 bash scripts/run_induced_signal.sh single)
python analysis/iteration3_signal.py --single "$d/engine/results/03_single_electron/readout_smoke" \
  --weighting "$v/weighting" --plate "$v/plate" --output "$d/single_analysis"
python tests/check_depth_replay.py "$d" "$v/weighting"
```
