# 结果目录组织与读取路径

当前结果按物理职责集中，入口位于项目 `results/README.md`。2026-12-04 整理保留历史 run ID、原始数据、日志及记录的物理工作条件，不修改原始结果内容。

| 路径 | 内容 |
|---|---|
| results/01_field_validation/ | 独立 FEM、场图验证证据 |
| results/02_gas_transport/ | 气体输运及项目局部 Magboltz 修正版 |
| results/03_single_electron/ | 单电子研究及汇总，history/ 存早期有效物理数据 |
| results/04_primary_ionisation/ | 独立 HEED 初级电离及解析模型比较，history/ 存早期版本 |
| results/05_muon_response/ | μ 子本征响应，event0/ 和 smoke_8857/ 分别为共同事件对照，incomplete_parents/ 为未完成父批次证据 |
| results/06_parameter_scans/<scan_id>/ | scan_manifest.json、scan_summary.csv、root/scan_summary.root，points/<run_id>/ 原始工作点 |
| results/07_verification/phase0、phase1、phase2 | 历史基准、回归、测试、source manifest |
| archive/results/cleanup_20261204_01/ | 已被替代的分析、临时及废弃运行（非永久删除） |

每个运行 ID 不可覆盖，目录路径由 `config/result_paths.py` 分配（所有 runner 自动分类）。扫描点采用同一 scan 任务的 points 子目录；`scripts/run_scan.py` 与单电子 runner 共享该位置。

整理时生成 `results/catalog.json`，包含旧路径→新路径、完整性核验结果。历史 JSON、ROOT metadata、日志、本地库 manifest 中的旧路径代表**运行当时的真实位置**，不进行原地重写。输入路径解析器按完整路径前缀和 catalog 映射找回相同实体，不按文件名猜测。历史 loader 记录仍与其原始加载路径核对，现存库按新路径重新计算 SHA-256。

```bash
# 输入路径查询（旧位置可以解析；输出为当前绝对路径）
python3 config/result_paths.py resolve results/phase2_primary_ab3_1796377612
# 使用新目录路径更直观
B2B_PRIMARY_RUN=results/04_primary_ionisation/phase2_primary_ab3_1796377612 \
 B2B_GAS_RUN=results/02_gas_transport/phase2_gas_1796377170 \
 B2B_EVENTS=1 B2B_ACTIVE_SIDES=B bash scripts/run_muon_response.sh
```

提示：旧 CMake build 目录包含旧工作路径，保留作为当时构建证据，而不是可直接复用的增量构建目录。最新运行会创建新 build，不需要迁移历史 CMakeCache。数据目录搬迁不意味历史物理结果已重新模拟。

## 本次搬迁验收（2026-12-04）

- 原 78 个一级目录和 5 个顶层文件：83 项均完成搬迁；保留 5,178 个原始文件、约 1,434.65 MiB。逐项核对文件数、字节数及非 build 数据文件 SHA-256 集合摘要，未删除任何原始内容。
- 15 个弃用/重复目录移入归档，实际有效研究数据、历史回归和未完成父批次证据留在对应类别。
- 整理后 83 个旧路径全部可解析，10 个 μ 子来源链接（包含 checkpoint 运行）、6 组扫描及 12 个点的关联数据已核验；12 个物理源码/配置/构建输入和九个 ANSYS 输入哈希不变。
- 27 个 Python 单元测试及 2 个回归工具自测通过。使用旧路径实测固定种子单电子 16 事件/16034 端点和旧 HEED 21 簇/29 电子全字段、ROOT 精确回归；移动后的局部 Magboltz 库哈希和历史加载路径核验通过；同一 μ 子五范围旧路径分析/ROOT 回读通过。
- 几何、气体配比、雪崩及时间算法不变。未重新运行昂贵的雪崩统计任务；新运行目录的分配及扫描点路径由单元测试核验。

验收记录：`results/07_verification/relocation_20261204/`。
