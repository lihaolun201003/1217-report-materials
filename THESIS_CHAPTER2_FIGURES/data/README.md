# 图件数据

`structure_examples.json` 记录图 2-14 的原始路线、平面段索引和 S、Z、Q 单元索引。所有索引从 0 开始，指向当前仓库冻结基线的原始记录。可用 `audit_sources.py --router-root <path>` 重建并逐项比对。

图 2-4、2-7、2-8、2-14、2-15、2-16、2-17 直接读取仓库的 `experiments/variable_bend_radius_1024/00_baseline_frozen/`。绘图目录仅保存必要的索引。
