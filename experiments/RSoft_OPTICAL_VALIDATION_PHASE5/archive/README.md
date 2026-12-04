# Phase 5 证据归档

[证据总账](../OPTICAL_EVIDENCE_LEDGER.csv)列出各阶段报告、核验和数据的相对位置与 SHA-256。[实验状态](../EXPERIMENT_STATUS.csv)按 A–Q 组织现有阶段目录，给出实际执行状态和适用域。光学指标与配对误差保留在各阶段原表。数据文件原生读数、派生指标和证据分级以原表字段为准。

- [原生尝试索引](native_attempt_index.csv)按阶段、完整输入键和尝试 ID 去重。发射证据、初始回执和验收回执独立定位。初始失败经核验通过时保留两类回执。重试保持独立的启动记录。
- [原生文件索引](native_file_index.csv)含阶段相对路径、文件大小和 SHA-256。 `observed_sha256` 来自归档构建者读取，`recorded_native_sha256` 来自原回执。使用全字段核验可读回后者。
- [历史引用索引](historical_case_index.csv)按可辨识归档命名空间与原生尝试相对路径去重。指定仅读的 1024 资料根目录后可复核当地 deck。无法匹配归档命名空间的引用单列。历史索引统计已使用的定位符，长期历史运行总量仍以各原始归档为准。
- [复用与派生索引](reuse_and_derived_index.csv)区分可去重的哈希缓存请求、派生执行事件、计算输出文件、派生系列和未启动的预检异常。系列包含不同统计单位，无统一物理仿真次数。
- [原件哈希复核](historical_original_verification.json)记录五阶段目录可复核的 232 个 1024 原始文件，含 deck、监视器和部分场。同目录名称和散列与 B、D、E、F、I 的原始参考表逐项相符。
- [归档校验](archive_verification.json)提供汇总、生成文件的 SHA-256 以及历史根目录是否核验的状态。

有效输出指该阶段接受的原生输出。它包括对照和诊断，工程证据等级仍由各观测量的验收条件独立确定。E 的一项原生计算有完成日志与原始输出，但长路径导致后续验收回执中断。J 的 4 项和 L 的 2 项最初判失败，独立复核对照原回执哈希后重判。D、H 和 P 的长路径预检异常没有原生进程。

原生工程、场、监视器、求解器日志及大型数据留在相同的本地阶段相对路径。索引只包含相对定位与哈希，原始记录原样保留。

| 数值验收条目 | 对应证据 |
|---|---|
| 研究目的、实际几何、材料、求解器及版本 | 阶段报告及配置表。单例 `design.ind`、`case.json` 或 `execution.json` 记录实际输入、软件身份与调度参数 |
| 输入模式、输出端口、窗口、网格、步长、PML 和对照 | 各阶段原始 deck、输入模式文件、输出索引，以及报告中的配对规则和数值检验 |
| 原始线性功率、可用复场、归一化及处理方式 | 各阶段监视器、场文件及配对数据。G、I、O 的验证文件给出绝对功率、方向和相位的缺项 |
| 收敛、不确定度、分级和物理适用域 | 原配对收敛表、独立复核与报告。验证数据和条件候选各沿用源表的等级、单位及适用条件 |

复跑命令在 Phase 5 根目录执行。可选参数 `--historical-root` 需要指定同一份历史归档根目录，用它生成过索引时，复核也传入同一参数。默认跳过已有原生回执哈希的大型场文件字节读取。历史目录仍在时，本次最终索引使用该目录参数。原生文件清单只在结果报告变更时可以经原 SHA-256 核验后用 --reuse-file-index 复用，同时重新读取求解回执和 Q 报告。全量核验可能读取数 GB。

```powershell
python -B scripts/build_evidence_archive.py --historical-root $HistoricalRoot
python -B scripts/build_evidence_archive.py --verify --reuse-file-index --historical-root $HistoricalRoot
python -B scripts/build_evidence_archive.py --verify --verify-fields --historical-root $HistoricalRoot
python -B scripts/verify_native_history.py $HistoricalRoot
```
