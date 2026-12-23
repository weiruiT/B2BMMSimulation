# 结果目录整理方案与阅读入口

## 当前实测盘点

本次建立 V1 之前的实际占用记录位于 results/07_verification/response_library_v1/result_sizes.txt。细分目录记录为 verification_sizes.txt、particle_sizes.txt。

| 目录 | 占用（du -sh） | 内容 |
|---|---:|---|
| 01_field_validation | 52 MB | 有限元与场图检查 |
| 02_gas_transport | 11 MB | 气体输运表与图 |
| 03_single_electron | 445 MB | 单电子增益和雪崩 |
| 04_primary_ionisation | 1.2 GB | HEED 原初电离 |
| 05_muon_response | 79 GB | 完整粒子响应，1610 个直接子目录 |
| 06_parameter_scans | 373 MB | 参数扫描 |
| 07_verification | 1.8 GB | 验收、迭代、实验性模型 |
| 08_response_library/reference_v1_pilot | 93 MB | 新的可复用 V1 输入包 |

H32 的 20261212 验收目录占约 768 MB，旧 iteration2 H32 目录约 284 MB。最大的磁盘占用来自完整粒子响应。整理 07 可以改善阅读体验，归档或删除大体积数据需独立审核。

## 建议的逻辑结构

```
results/
  README.md                       # 入口、当前状态、目录链接
  catalog.json                    # 历史路径映射
  01_field_validation/            # 已有正式输入证据
  02_gas_transport/
  03_single_electron/
  04_primary_ionisation/
  05_muon_response/
    campaigns/                    # 当前正使用的 campaign manifest
    ...                           # 已有 run ID 保持原位置
  06_parameter_scans/
  07_verification/                # 独立测试、数值验收、试验性研究
  08_response_library/
    reference_v1_pilot/           # 六条低增益先导模板
    reference_v1_primary_plan.json
    reference_v1/                 # 用户完成独立留出后建立
  09_analysis_delivery/           # 建议未来集中整理可直接阅读的报告及图表
    reference/
    h32/
archive/
  results/
    ...                           # 已确认退役的试验批次
```

将用途与物理状态同时写入索引。当前建议保留这些入口。

| 用途 | 当前实际路径 | 状态 |
|---|---|---|
| 最近团簇和电离库 | 04_primary_ionisation/psi_pi_minus_ab3_20261205、phase2_primary_ab3_1796377612 | Reference 数据 |
| 单电子经验增益 | 03_single_electron/phase02_reference_combined_20261205 | Reference 数据 |
| 完整粒子参考 | 05_muon_response/campaigns/psi_pi_minus_2000_20261205 | 生产计划与受验收的数据 |
| 原初电子感应读出 | 07_verification/reference_readout_20261213 | 小样本验证 |
| Level 1 | 07_verification/level1_20261215 | 收集代理 |
| Ar 离子与总电流 | 07_verification/ar_ion_proxy_v1 | 单次雪崩验证 |
| 归一化模板 | 07_verification/ion_template_v1 | 先导及正式待运行计划 |
| V1 可移植数据 | 08_response_library/reference_v1_pilot | PILOT / PARTIAL |
| H32 | 07_verification/{iteration2_h32_20261210,h32_mirror_20261212} | 暂缓验收 |
| 软件回归 | 07_verification/phase0、phase1、phase2 | 证据 |

未来可把 09 作为报告、图表与数据入口，引用历史 run ID 或使用独立的精简输出；原始数据仅保存一份。顶层索引用相对路径。每个报告标明 source manifest、物理模型、统计口径、VERIFIED/PARTIAL 等状态。

## 实体迁移的执行顺序（待单独授权）

1. 读取全部 campaign、结果元数据、Phase 5 审计及代码路径引用。区分正在使用的冻结输入、可再生成的构建目录、正式原始输出和已经退役的试验。
2. 第一轮仅建立导航和逻辑目录。新产物固定归入 08，用户可直接查看当前 V1，而历史路径继续有效。
3. 以同一文件系统内的单个批次为迁移单位，先登记源路径、目标路径、大小、文件数和 SHA256；对路径依赖逐个更新解析规则，保留原始 metadata。
4. 复核源与目标所有文件、ROOT 回读、campaign 接受状态、Phase 5 输入与 V1 重建测试。对于绝对路径硬编码的旧入口，先改造为明确的路径解析或保留兼容链接。
5. 仍依赖旧路径的结果保留原位置。待用户审核归档清单后再归档。针对磁盘释放另外列出可重建文件清单，禁止将已验收的端点或冻结 HEED 输入当作临时文件处理。

## 实际整理交付

[分类阅读入口](../results/09_analysis_delivery/README.md) · [可搜索运行索引](../results/09_analysis_delivery/index.html) · [Windows 快捷方式](../results/09_analysis_delivery/Windows/)。

已创建四组分类浏览目录、对应的 WSL 相对路径链接与 Windows 快捷方式，以及详细的 CSV 和网页索引。完整源文件盘点保存于 09_analysis_delivery/00_inventory。旧目录中的绝对路径和 run ID 是当前生产恢复和 Phase 5 证据引用的一部分，因此本轮采用逻辑分类并保留实际源路径。

- 已盘点 194867 个源文件条目、52271 个目录，其中一级运行目录 1686 个、额外嵌套运行 62 个。源文件逻辑字节数 87,898,483,075。
- 整理前后源文件路径、大小、mtime、device、inode、链接目标及目录清单指纹一致。原 README 导航增加入口，catalog.json 不改动。
- 1465 个已接受 campaign 任务和 3 个独立 event 0 结果执行既有 ROOT/CSV/JSON 验收，错误数为 0。共 484 条三供电配置齐全事例。
- Phase 5 18 个工作场/权重场等哈希、审计中的 60 个输入哈希、V1 数据包哈希和四个粒子入射点轻量抽样通过。旧 catalog 所有 moved 记录可解析，3 项路径测试通过。
- 已接受样本、失败及中断历史全部保留。32 个离子计划、20 个漂移传播计划和 14 个 HEED 新角度计划未启动。

实际物理迁移尚未必要实施。未来若需要释放磁盘或改变原始路径，另按前述迁移和内容校验流程实施。
