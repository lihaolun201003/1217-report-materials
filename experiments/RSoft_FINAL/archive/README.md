# 历史归档与文件完整性

[历史版本索引](historical_versions.json)记录光学研究基线提交、各阶段本地目录、历史版本提交以及原始清单的 SHA-256。[逐文件索引](phase_file_sha256.csv)记录全量本地文件相对路径、字节数、SHA-256、证据类型与基线仓库路径。原始清单核对中发生的变化或缺失另见[原始清单差异](historical_manifest_deltas.csv)。

本次计算了 28,272 个本地文件的 SHA-256，共 9,938,926,434 字节。原清单列出的 28,191 个项目全部复核通过，缺失和哈希差异均为 0。

四阶段完整原始结果分别保存在工作区的 `仿真/RSoft_OPTICAL_VALIDATION_1024` 和 `experiments/RSoft_OPTICAL_VALIDATION_PHASE2`、`experiments/RSoft_OPTICAL_VALIDATION_PHASE3`、`experiments/RSoft_OPTICAL_VALIDATION_PHASE4`。保留历史成功、失败和中断输出。索引记录原位置，局部大光场由本地历史目录或已有压缩包提供。

[压缩包校验表](local_zip_sha256.csv)收录工作区中的阶段归档压缩包。恢复 Phase 3 原始大输出时，以 `restore_chain.json` 的顺序在单独恢复目录解包基础包、暂停覆盖包和最终覆盖包。Phase 4 使用其单独的 RAW 包。Phase 1 历史发布材料中的分组包可按分组索引定位。复核解包文件时按 `phase_file_sha256.csv` 判定同相对路径的预期校验值。已发布的报告、项目文件、轻量输出和处理脚本可以在历史提交中取得。

还原到隔离目录后，可运行以下文件审计。它会重建索引，输入只读。若仅校验当前交付文件，使用最终目录的 `SHA256SUMS.txt`。

```powershell
python experiments/RSoft_FINAL/scripts/audit_phase_evidence.py --workspace "<完整历史工作区>" --repository "<包含基线提交的 Git 检出>"
```
