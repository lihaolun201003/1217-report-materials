# Phase 5 发布范围

本地和 GitHub 当前 `main` 的源快照为 `922eb87d3aa174afe2ff72b4132c88d77dbf3cf3`，远端为 [lihaolun201003/1217-report-materials](https://github.com/lihaolun201003/1217-report-materials)。工作树的 Phase 5 归档为未跟踪目录。正式发布由协调会话执行。

`archive/PUBLISH_ALLOWLIST.csv` 提供仓库相对路径、文件长度、SHA-256、解包目的、原始摘要及转换类型。大型派生输入以确定性 gzip 表示。带机器位置的复跑输入仅转换 provenance 路径前缀，记录原件与可移植副本的独立 SHA-256。已压缩的 N 大型全拓扑矩阵保留在本地源目录，Q 使用已核验的有效性掩码。`archive/PUBLISH_EXCLUSIONS.csv` 是本地逐文件排除清单。其范围涵盖原生工程、求解器日志及场数据、运行控制和缓存、含机器位置或软件许可内容的文件、未经审核的格式及已由 gzip 复现包表示的大表。原件继续留在原有位置。归档索引通过相对位置和哈希追溯。

发布前以 `python -X utf8 -B scripts/phase5_publication.py verify` 检查范围、内容、哈希和解包。使用 `paths` 输出精确暂存清单（含清单自身）。在独立暂存环境、固定源提交下按清单暂存，保持文件字节一致。Phase 5 的 Git 属性禁用字节换行转换。随后 `verify-index` 用暂存区路径集合和 Git blob SHA-256 比较。应确认未经授权的路径、删除或覆盖项为零，再由协调会话完成正常提交和推送。