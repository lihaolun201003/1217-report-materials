# 复现方法

Phase 4 以相邻 Phase 2 和 Phase 3 目录、原有 Phase 1 本地目录及冻结布线结果为输入。输入组别与 SHA-256 由 00_baseline_audit/source_audit.json 和 Phase 3 的方案证据表记录。已有原生输出和大光场保持原目录。复场重处理使用 Phase 3 原始归档链。

Windows 环境需要 RSoft 2020.03 CPU、Python 3.10、NumPy、SciPy、Matplotlib、Shapely 2、psutil 及 pywin32。原生算例在开始前核对安装二进制及冻结输入哈希。几何读取工作区中 work/1130-report-materials 和 work/1217-real-engineering-512 的冻结布局，以证据表的哈希校验工作树或相应 Git 对象。

    python scripts/audit.py
    python scripts/normalization.py
    python scripts/native.py
    python scripts/curve_case.py
    python scripts/native.py --supplement
    python scripts/geometry_mapping.py
    python scripts/database.py
    python scripts/network.py
    python scripts/deliver.py
    python scripts/package.py

创建实验根目录的 PAUSED 可暂停新提交并终止正在运行的原生进程树。解除后重复相同命令会优先验证缓存。每次尝试单独保留执行元数据和资源采样。原生 .fld、辅助基模场和其他大型输出保存在 MANIFEST 指定的本地归档，解压时保持相对目录。

矩阵使用同一固定线路 ID 向量。第一轴为激励源，第二轴为受扰输出。估计和采样敏感性按线性功率保存。NaN 配合 has_crossing 与 missing 区分未建模和缺失系数。partial_power 是可观察项的小计。同相数据只表示敏感性情景。fund_crossing_plus_parallel_scenario 加入了可匹配的相邻层平行直段贡献。

若输入通道互不相干，任意发射功率向量 p 的受扰输出按矩阵列逐项计算 Σ pᵢHᵢⱼ。逐路 CSV 的等输入累计量采用 pᵢ=1，且只对已有项求和。同一源对同一受扰输出的同相场景用各路径振幅模值之和的平方。路径相位和输入相关性需要另行给定。
