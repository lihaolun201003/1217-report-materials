# Phase 5 复跑

## Q 派生结果

验收环境为 Python 3.10.11、NumPy 2.2.6、SciPy 1.15.3、Shapely 2.1.2、psutil 7.2.2。板级重建需要 Python 3.10+、NumPy 和 Shapely 2。Windows 队列入口使用 PowerShell 和 psutil。历史几何与原生复跑按各阶段说明加载依赖。报告中的计数使用核定输入与各表标明的母体。建议从源提交或包含同一冻结路线的后续发布检出，在 Phase 5 目录执行以下命令。

```powershell
python -X utf8 -B scripts/phase5_publication.py verify
python -X utf8 -B scripts/phase5_publication.py restore
python -X utf8 -B scripts/build_optical_db_v2.py --check
python -X utf8 -B scripts/evaluate_q_boards.py --portable-provenance --output board_results/replay
python -X utf8 -B -m unittest discover -s tests
```

上述命令用于 Git 发布副本。解包核对发布与恢复 SHA-256，遇到不匹配原件或已校验副本的同名文件即停止。本机已有历史原件时，以同一命令省略 `--portable-provenance` 读取原始字节。使用 `python -X utf8 -B scripts/build_optical_db_v2.py --check --verify-native` 额外回读本机 H 原生证据。Q 的独立输出可写入自选空目录与发表表对照。共享运行状态入口为 `RUN_PHASE5.ps1`、`PAUSE_PHASE5.ps1`、`RESUME_PHASE5.ps1`、`STOP_PHASE5.ps1` 和 `CHECK_STATUS.ps1`。各阶段历史入口位于各自目录。Q 只复跑派生计算和验收。独立复核发布清单及科学输出可执行 `python -X utf8 -B scripts/verify_publication_replay.py`，在临时目录提取冻结 Git 快照和经过筛查的发布文件。

## A–P 原生及派生证据

[阶段索引](STAGE_INDEX.md)链接每份阶段报告和复算说明。[证据账本](OPTICAL_EVIDENCE_LEDGER.csv)记录入库状态、源文件和域。[原生索引](archive/README.md)给出本地原始运行、输入键、求解器身份、状态及输出完整性证据。原生复跑使用安装的 RSoft 2020.03 和授权源数据。历史大型场与私有环境输入由本地索引定位。Q 所需的大型派生表和 N 的模型数组按可验证压缩包归档。

用各方案报告确认端口定义、输入模式、参考长度、计算窗、细化误差及是否经过原生功率校准。对于相同输入和版本先核对哈希缓存。保持原生资料目录只读。