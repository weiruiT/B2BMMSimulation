# 正离子电流模板与 Level 1 快速模拟

Reference 3 mm，AB 双面供电，Mesh −760 V，名义漂移场 3500 V/cm，电子气体 Ar/CO₂/CF₄ = 45/15/40。离子速度沿用 [AR_ION_PROXY](AR_ION_PROXY.md) 中纯 Ar 的场依赖迁移率，离子扩散关闭。本轮研究使用已经保存的独立单电子雪崩电离出生点。

## 定义

每次雪崩完整追踪全部正离子，得到理想 AB 权重电极的有符号电流。将时间零点放在首次电离所在 0.25 ns 时间格的左边界。统一相对时间窗口为 0–750 ns。定义电荷幅值和电流形状

```
q_i = - integral I_i(t) dt
f_i(t) = - I_i(t) / q_i
integral f_i(t) dt = 1
```

因此 f 的单位为 ns⁻¹。保留电流的正负变化。对各雪崩等权平均得到公共模板，各雪崩的离子数不作为形状拟合权重。保存 Q_long 以检查读出窗外净电荷。比较留一法或独立检验样本的 L1 距离、累计电荷最大差、时间重心差、50 ns CR-RC 峰值相对差和 CFD20 偏差。模板幅度独立检验 q_i/ni 的涨落。此次没有预设实验精度要求，形状相容性采用实测差异描述。

## Level 1 接入

可选参数 `--ion-template` 接受 study/template.json。既有的 HEED 配对、恒速漂移及随机增益抽样流程继续适用。根据抽中的增益记录取同源 ni 和 n_collected。正离子幅度为训练样本平均 q_i/ni 乘该次抽样 ni。电子快信号幅度暂用 B 面已匹配历史的电子感应积分除以 1930 个收集电子，再乘抽样 n_collected。以名义 Mesh 到达时间作为首电离时刻近似，两种分量在同一时间原点平移。电子快分量采用瞬时电荷脉冲。离子分量先对经验电流形状计算成形波形，再与电子分量叠加。若某次 n_collected=0 而 ni>0，离子分量仍然存在。零收集统计和有信号波形的时间条件分别定义。

原 Level 1 的 Q=G e 代表收集电荷代理。在模板模式中读出波形由上述两个近似分量生成，收集电荷仍单列。Events 中第一到达时间和电荷重心仍为原收集代理定义，peak_norm 和 cfd20_ns 对应新的成形波形。TemplateCharge 保存 prompt_fC、ion_fC、total_fC 幅值、ni 和 outside_training_seeds（正离子数超出训练样本范围的初级电子数）。真实电子感应形状、离子迁移率、近网输运、时间偏移分布及跨侧感应需要后续微观验证。公共模板通过对称参考模型迁移到两侧。

## 手动运行

在 WSL 内执行以下命令。历史完整离子计算引擎已构建，正式计划的 32 个样本为按 A/B 与离子数四分位分层的 16 个训练和 16 个留出，共 219465 个离子。正式任务尚由用户启动。任务按独立目录保存，失败可在新 attempt 重试，接受结果不会重复执行。建议按 4–8 条分批，超时取决于雪崩尾部。

```bash
cd ~/workplace/B2BMM_Simulation
unset LD_LIBRARY_PATH PYTHONPATH ROOTSYS CMAKE_PREFIX_PATH
source ~/miniforge3/etc/profile.d/conda.sh
conda activate hep_env
source ~/garfieldpp/install/share/Garfield/setupGarfield.sh
export GARFIELD_INSTALL=$HOME/garfieldpp/install
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
D=results/07_verification/ion_template_v1
E=results/07_verification/ar_ion_proxy_v1/engine
python phase5/ion_template.py execute "$D/manual" "$E" --limit 8 --timeout 3600
# 重复上一命令直至 32 个 receipt.json 齐全
find "$D/manual" -name receipt.json | wc -l
python phase5/ion_template.py analyze "$D/manual" "$D/manual_study"
bash scripts/run_level1.sh --beam pi0 --events 1000 --seed 20261215 --ion-template "$D/manual_study/template.json" --output "$D/manual_level1"
python tests/check_level1.py "$D/manual_level1"
python phase5/plot_ion_template.py "$D/manual_study" "$D/level1_base" "$D/manual_level1" "$D/manual_figures"
python3 /mnt/c/Users/Administrator/.codex/tools/LocalGallery/gallery.py "$D/manual_figures"
```

所有正式数据仍带探索性模型标识，物理验收应依据留出样本表现及完整微观粒子事例闭环对照。每个批次用新的分析输出目录。原始结果保存在各 attempt。

## 已执行的诊断

[图集](../results/07_verification/ion_template_v1/figures_final/gallery.html) · [模板与留一法误差](../results/07_verification/ion_template_v1/study/metrics.csv) · [事例比较](../results/07_verification/ion_template_v1/figures_final/level1_comparison.json)

5 次新增离线重放与此前 B0 的完整离子计算构成 6 条独立雪崩，3 A、3 B，4340 个正离子。离子数范围 210–1976。原始输入均来自既有连续微观计算。新增离线重放累计约 283 s，单次 15–137 s，含场加载。正式计划 219465 个离子的粗略串行核时量级为数小时，按新增诊断总耗时线性外推约 7.3 h，实际成本受回流长轨迹和加载时间影响。

| 留一法观测 | 六条雪崩范围 |
|---|---:|
| 电流 L1 距离 | 0.0243–0.0864 |
| 累计电荷最大差 | 0.0112–0.0427 |
| 逐离子电荷预测相对误差 | −1.25% 至 +0.63% |
| 归一化成形峰值相对误差 | −3.62% 至 +4.75% |
| 离子成形 CFD20 偏移 | −0.553 至 +0.738 ns |

共同模板训练平均电荷为 1.43994×10⁻⁴ fC/ion。电子快信号系数约为 1.5595×10⁻⁵ fC/collected electron。时间形状的主要差异位于电流下降阶段。低离子数的探索性数据支持尝试共同模板，正式高增益适用性为 PARTIAL。六条样本全部用于探索性模板的训练，留一法误差仅供先导研究。

采用相同 π⁻ 350 MeV/c 正入射 HEED 事例、随机种子和增益抽样，执行两组各 1000 次，950 个独立源 ID。两组 electrons.csv 完全相同。AB 模型结果如下。

| 50 ns 成形，连续 CFD20 | 收集代理 | 正离子模板＋电子快分量 |
|---|---:|---:|
| 平均峰值（归一化） | 55.88 | 41.44 |
| CFD20 均值 ns | 17.104 | 37.112 |
| CFD20 标准差 ns | 4.206 | 3.575 |
| 有效共同事件 | 1000 | 1000 |

配对时间偏移均值 +20.008 ns，标准差 1.223 ns。模板方式的平均电子和正离子积分幅值分别为 5.495 和 52.056 fC。58061 个漂移区电子中 40154 个抽样有正离子且离子数超出先导训练范围（69.16%）。预测属于探索性外推，时间标准差变化需后续确认。运行耗时分别 9.04 与 10.90 s，均包括历史数据读取和 ROOT 输出。

软件 VERIFIED。Phase 5 Python 11/11，项目 Python 65/65，历史固定种子回归前后通过。ROOT 全量回读分别验证 48000 个采样幅度，最大绝对差为 2.27×10⁻¹³、1.71×10⁻¹³。当前研究仅使用离线历史数据，正式高增益留出检验 DEFERRED。
