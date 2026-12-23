# Iteration 2 · H32 编织 Mesh 接入与验收

## 结论

H32 的几何、ANSYS 场图、独立 HEED 注入和 Garfield++ 装载已接入。当前场图的**近网周期接缝电场连续性为 BLOCKED**。整周期平移与节点电势通过，但气体区的接缝单侧场极限有 162 组超差，最大场矢量差为 **1,611 V/cm**，最大局部相对差为 **17.9%**。按场图验收门禁，H32 单电子雪崩、与 reference 的倍增和收集对比、H32 正式生产均停在该条件上。

开发和验证在[独立源码副本][checkout]中完成。当时原工作树有用户已启动的 reference campaign，控制器会为后续任务从原工作树重新编译，且按源码 SHA-256 验收。为避免中途改变这批任务的源码，原源码、已有产出及 manifest 留在原处。已提供通过 `git apply --check` 的[接入补丁][patch]。软件环境沿用现有 WSL `hep_env`、ROOT/PyROOT 6.38.04 及 Garfield++ 安装。

## 几何配置与工作点

原文件来自 `/mnt/f/ANSYScleanWork/B2B_MM_meshop/fieldmaps/woven_H32_gui01`。核对了 `geometry.txt`、`woven_geometry.txt`、NLIST、ELIST、MPLIST、四个基底、DIRECT_CHECK 和 periodic_check。原始文件的 SHA-256 已记录。Reference 继续使用原九数值文件、直径等于外包络高度、`[0,p]²` 镜像半单胞。H32 通过旁车文件和九字段文件共同定义，`B2B_GEOMETRY_PROFILE=woven_H32` 可显式选择，`B2B_BASIS` 可指定同一套完整文件的位置。 [H32 原始输入 SHA-256][hashes]

| 量 | H32 实际值 |
| --- | --- |
| 节距、丝径 | 78.15385 μm、23 μm |
| 外包络、编织起伏振幅 | 32 μm、4.5 μm |
| X/Y 边界、周期 | 每轴 −0.039076923 至 0.117230769 mm，2p = 0.156307692 mm，普通平移周期 |
| A 面 z，阳极、Mesh 内侧、中心、外侧、阴极 | 1.000、1.100、1.116、1.132、4.132 mm |
| B 面 z | 上述坐标反号 |
| 放大间隙、漂移间隙、PCB | 0.1 mm/面、3 mm/面、2 mm |
| ANSYS 材料 | MAT1 气体绑定 Garfield++ index 0，MAT2 PCB，MAT3/4 为 A/B Mesh |
| 直接解工作点 | 两面阳极 0 V，Mesh −760 V，阴极 −1810 V，名义漂移场 3500 V/cm |
| 气体条件 | Ar/CO₂/CF₄ = 45/15/40，293.15 K、760 Torr，Penning 关闭 |

ANSYS 长度由 mm 显式换算为 cm。A 侧向阴极为 $+z$，B 侧为 $-z$。单电子、HEED 随机入射和场探针使用完整横向单胞。A/B 共用同一入射线和时钟，B 侧保留从 A 侧起点到 B 气层入口的飞行时间。

## 场图验收

| 检查 | 状态 | 实际结果 |
| --- | --- | --- |
| 几何、拓扑、单位、材料 | VERIFIED | 3,122,033 节点、2,290,450 个 10 节点 SOLID123 单元。NLIST 边界与旁车匹配。MAT3/4 的实际 z 包络为 [1.100, 1.132] 与 [−1.132, −1.100] mm。 |
| 电极边界、基底叠加与实际直接解 | VERIFIED | 6 组电极电位最大误差 0 V。对 760/3500/760/3500 的直接解，全节点最大差 $1.603\times10^{-11}$ V，RMS $8.421\times10^{-13}$ V。 |
| X/Y 相对面节点电势 | VERIFIED | X 37,611 对、Y 37,555 对，独立按坐标配对，四个基底和直接解的最大节点电势差均为 0 V。 |
| Garfield++ 整周期平移 | VERIFIED | 两面 X/Y 共 1,152 对，材料和状态一致，最大电势差 $9.12\times10^{-9}$ V，最大场矢量差 $3.40\times10^{-5}$ V/cm。 |
| 工作场方向、放大区和漂移区体场 | VERIFIED | 两面 $sE_z>0$，其中 A 面 $s=+1$，B 面 $s=-1$。中心区均值 A/B 为 70,113.7/70,112.2 V/cm（放大）和 3507.068/3507.068 V/cm（漂移）。四条体区场积分的电势闭合误差均小于 0.00454 V。 |
| 对称工作点体场 A/B | VERIFIED | z 反射后的放大区场矢量最大差 160.74 V/cm，漂移区最大差 $1.10\times10^{-4}$ V/cm，均通过原体区筛查容差。 |
| 网丝包络内场图与材料抽样 | VERIFIED | 每侧 1,280 点，864 为气体、416 为非气体、0 个无定义点。网丝命中分类仍为 DEFERRED。 |
| Garfield++ 单胞接缝的实际场 | BLOCKED | 1,048 对气体极限、104 对非气体极限、0 状态不匹配。最大电势差 $5.64\times10^{-5}$ V，通过 0.001 V 容差。162 对气体场超出预设容差 $1\ \mathrm{V/cm}+1\%\times\max(\lVert\mathbf E_-\rVert,\lVert\mathbf E_+\rVert)$。 |
| FEM 网格收敛 | DEFERRED | 当前只有一套 H32 网格。 |

接缝检测分别在两张**实际**单胞面的气体侧以 0.01、0.02 μm 的距离取样，并线性外推到各自的单侧极限。该测量与 Garfield++ 把平移坐标映射回同一单胞的检查分别执行。超差位于距阳极约 0.099–0.152 mm 的近网区域。最大局部相对偏差点的场量级约 4,075 V/cm，差约 730 V/cm。162 组超差中有 159 组由边界法向分量主导。最大差点在 B 面的 Y 接缝，约 1,611 V/cm 的差来自 $E_y$。这定位了优先回查的两侧相邻气体单元和法向梯度。现场重复运行场预检得到同一失败结果，正式调度器也实际拒绝了这份预检并保持计划文件未创建。 [静电与直接解报告][static] · [运行体场报告][runtime] · [周期验收 JSON][seams] · [含场分量的逐点 CSV][points] · [生产门禁日志][gate]

## 输运、样本与回归

- **VERIFIED · H32 独立初级源。** 用实际 3 mm 气层、350 MeV/c 正入射生成 64 条 π⁻。A/B 分别有 773/711 个电离簇、1969/1679 个初级电子。64 组 A/B 共用横向入射坐标，B 侧入口相对 A 侧均晚 0.0189034 ns。ROOT 与 CSV 分析通过。此结果属于独立 HEED 初级电离。 [H32 源设置][primary] · [H32 HEED 验收日志][primary-log]
- **VERIFIED · Reference 固定种子回归。** 单电子 A/B 各 8 次注入，检查 16,034 个端点。Legacy HEED 1 条 μ 子，21 簇、29 初级电子。用 `tests/regression.py` 按零容差核对旧 CSV、端点、ROOT 数值、场探针和场图哈希。另将独立 reference HEED 128 条的 256 个事例侧、3075 个簇和 8042 个电子逐字段对照历史基准。跨目录对比校验配置快照字节和哈希。 [单电子][single-regr] · [Legacy HEED][heed-regr] · [独立 HEED][primary-regr]
- **VERIFIED · 关闭步进记录的 Reference 对照。** 4 次实际同种子雪崩以有/无 pre-step 记录分别运行，1,020 个端点与 `ne/ni` 逐值相同，共 977 个收集端点。两种模式均保持原生连续 `AvalancheElectron` 调用。H32 的对应物理对照为 **BLOCKED**。 [回调对照日志][callback]
- **VERIFIED · 软件测试。** 全 C++ target 构建完成，CTest 1/1，Python 单元测试 51/51，回归工具自测 2/2。覆盖旧格式、坏 H32 几何、周期节点匹配、不可用 Mesh 值与生产门禁。 [构建][build] · [Python][tests] · [CTest][ctest]
- **DEFERRED · H32 Mesh 诊断。** H32 保存原生终止状态和阳极收集，初级透过率、后代穿网产额、统计面扫描、旧圆柱网丝撞击推断一律不可用。CSV/ROOT 用 NaN 表示，JSON 汇总用 null。零收集仍计入完整注入分母。Reference 保留既有 Mesh 统计。

### 同工作点单电子对比

Reference 一列取既有 760 V、3500 V/cm、mid-drift 的 80 次注入/面。有效增益是每次注入的收集数，计入零收集。时间列限有收集的事例，表内为均值 ± SEM。H32 上电配置相同，关键场图门禁失败后没有生成雪崩样本。

| 量 | Reference A | Reference B | H32 |
| --- | ---: | ---: | --- |
| 雪崩规模 `ne` | 5023 ± 571 | 5998 ± 709 | BLOCKED |
| 阳极收集数／有效增益 | 5023 ± 571 | 5998 ± 709 | BLOCKED |
| 零有效增益概率 | 17/80 = 21.25% | 16/80 = 20.00% | BLOCKED |
| 阳极收集效率 | 63/80 = 78.75% | 64/80 = 80.00% | BLOCKED |
| 首达 (ns) | 15.291 ± 0.037 | 15.328 ± 0.039 | BLOCKED |
| 电荷重心 (ns) | 15.415 ± 0.037 | 15.459 ± 0.039 | BLOCKED |
| 事例内到达时间 RMS (ns) | 0.04345 ± 0.00079 | 0.04586 ± 0.00096 | BLOCKED |

完整标准差、Wilson 区间和样本源见 [reference 同工作点统计][reference]。

## 核心接口与修改文件

| 部位 | 接口及职责 |
| --- | --- |
| `field/compose_field.py`、`src/Simulation.hh` | 读参考格式与 H32 旁车、区分丝径和包络、显式单胞边界、匹配直接解工作点、旁车与求解记录入哈希。 |
| `src/check_field.cc`、`src/sample_field.cc` | 全周期体场及近网探针、整周期平移、接缝单侧极限、电极和材料检查。 |
| `src/single_electron.cc`、`src/heed_track.cc`、`src/primary_heed.cc`、`src/muon_response.cc` | H32 抽样、气层、Sensor 范围、同事例 A/B 关联和收集。 |
| `src/ElectronTransport.hh`、`src/TransportObservables.hh`、`analysis/summarize.py`、`analysis/phase2_muon.py` | 可选轨迹记录、延迟的 Mesh 指标、原生端点及有收集条件时间；校验 HEED 几何与 H32 旁车哈希。 |
| `scripts/run_common.sh`、`scripts/run_primary_heed.sh`、`scripts/run_validation.sh`、`scripts/run_scan.py` | 配置路由、元数据、H32 运行门禁、不可用统计的读出。 |
| `scripts/run_field_validation.sh`、`scripts/run_particle_batches.py`、`scripts/campaign_validation.py` | 独立场预检。H32 使用新 manifest 和匹配 HEED 源。生产前重新校验工作点、场图输入哈希与已通过的场预检；每项实际供电任务启动雪崩前另验自身工作场。 |
| `tests/test_woven_geometry.py`、`tests/test_transport.cc`、`tests/regression.py` | 几何与输出回归、参考场回调开关验证。 |

## WSL 手动命令

以下命令在[独立开发副本][checkout]运行。当前 H32 原始场图在第一个步骤会因接缝超差退出。换用修正后、按新目录完整导出的场图，且实际场验证通过后，才继续小样本确认及生产计划。正式任务数通过 `EVENTS` 明确设置，单次执行默认先限制为三个供电任务。

```bash
set -e
project=/home/thoriatong/workplace/B2BMM_Simulation
cd "$project/results/07_verification/iteration2_h32_20261210/checkout"
unset LD_LIBRARY_PATH PYTHONPATH ROOTSYS CMAKE_PREFIX_PATH
export B2B_CONDA_ENV=hep_env GARFIELD_INSTALL="$HOME/garfieldpp/install"
export B2B_GEOMETRY_PROFILE=woven_H32
export B2B_BASIS=/mnt/f/ANSYScleanWork/B2B_MM_meshop/fieldmaps/woven_H32_gui01
export B2B_HV_A=760 B2B_HV_B=760 B2B_ED_A=3500 B2B_ED_B=3500
py="$HOME/miniforge3/envs/hep_env/bin/python"
stamp=$(date +%Y%m%d_%H%M%S)
field_id="woven_H32_field_$stamp"
B2B_RUN_ID="$field_id" bash scripts/run_field_validation.sh

# 工作场通过后，先做小样本验证。仅 debug 模式记录主电子步进路径。
B2B_RUN_ID="woven_H32_smoke_$stamp" B2B_ACTIVE_SIDES=AB B2B_EVENTS=4 \
  B2B_START_MODE=mid_drift B2B_OUTPUT_LEVEL=standard bash scripts/run_validation.sh
B2B_RUN_ID="woven_H32_smoke_debug_$stamp" B2B_ACTIVE_SIDES=AB B2B_EVENTS=4 \
  B2B_START_MODE=mid_drift B2B_OUTPUT_LEVEL=debug bash scripts/run_validation.sh

# 小样本物理验收与同种子端点比较通过后，手动另建生产计划。
EVENTS=100
primary_id="woven_H32_pi_minus_primary_$stamp"
B2B_RUN_ID="$primary_id" B2B_PRIMARY_PARTICLE=pi- B2B_MOMENTUM_EV=350000000 \
  B2B_PRIMARY_SIDES=AB B2B_EVENTS="$EVENTS" B2B_THETA_DEG=0 bash scripts/run_primary_heed.sh
campaign="woven_H32_pi_minus_$stamp"
manifest="results/05_muon_response/campaigns/$campaign/campaign.json"
"$py" scripts/run_particle_batches.py --manifest "$manifest" --campaign "$campaign" \
  --primary "results/04_primary_ionisation/$primary_id" \
  --gas "$project/results/02_gas_transport/phase2_gas_1796377170" \
  --field-gate "results/01_field_validation/$field_id" \
  --events "$EVENTS" --hv 760 --ed 3500 --raw-terminals
"$py" scripts/run_particle_batches.py --manifest "$manifest" --resume --max-new 3
# 用户正式启动时才加 --execute。
"$py" scripts/run_particle_batches.py --manifest "$manifest" --resume --execute --workers 3 --max-new 3
```

原 reference campaign 停止使用当前主工作树后，可在主项目根目录用 `git apply --check` 检查[接入补丁][patch]，再用 `git apply` 合入源码。既有 reference manifest 仍按自身历史源码哈希继续验收，使用原版本的工作树；H32 新计划绑定自己的 profile、场图和冻结源。

[checkout]: ../results/07_verification/iteration2_h32_20261210/checkout/
[patch]: ../results/07_verification/iteration2_h32_20261210/iteration2_h32.patch
[hashes]: ../results/07_verification/iteration2_h32_20261210/h32_inputs.sha256
[static]: ../results/07_verification/iteration2_h32_20261210/h32_ab_field/fieldmap_validation.json
[runtime]: ../results/07_verification/iteration2_h32_20261210/h32_runtime/field_runtime_validation.json
[seams]: ../results/07_verification/iteration2_h32_20261210/h32_runtime/woven_periodicity_validation.json
[points]: ../results/07_verification/iteration2_h32_20261210/checkout/results/01_field_validation/iteration2_H32_field_20261210/csv/woven_periodicity_samples.csv
[gate]: ../results/07_verification/iteration2_h32_20261210/production_gate_negative.log
[primary]: ../results/07_verification/iteration2_h32_20261210/checkout/results/04_primary_ionisation/iteration2_H32_primary_pion_20261210/primary_settings.json
[primary-log]: ../results/07_verification/iteration2_h32_20261210/h32_primary.log
[single-regr]: ../results/07_verification/iteration2_h32_20261210/regression_single_final.log
[heed-regr]: ../results/07_verification/iteration2_h32_20261210/regression_heed_final.log
[primary-regr]: ../results/07_verification/iteration2_h32_20261210/regression_primary.log
[reference]: ../results/07_verification/iteration2_h32_20261210/reference_760_intrinsic.json
[callback]: ../results/07_verification/iteration2_h32_20261210/reference_callback_diagnostic.log
[build]: ../results/07_verification/iteration2_h32_20261210/build_all.log
[tests]: ../results/07_verification/iteration2_h32_20261210/unittest_delivery.log
[ctest]: ../results/07_verification/iteration2_h32_20261210/ctest.log
