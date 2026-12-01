# RSoft 交叉损耗与串扰专项验证

本轮统一采用 1310 nm、7×7 μm 阶跃芯区、折射率 1.5065/1.5000、R15 圆弧和 50 μm 层距。局部仿真采用实折射率。0.05 dB/cm 名义传播衰减作为整板长度项计算。

45° 基模附加插损由旧 BeamPROP 的 0.01740 dB 升至几何修正后的 0.02985 dB。同网格 FullWAVE 为 0.05264 dB。已测几何改动解释约 35.3% 的原差异，剩余 0.02279 dB。 本轮最细全波网格为 0.12 μm，相应基模附加插损为 0.03751 dB。

90° 半域复现同网格全域结果，0.15 μm 中心端口基模串扰约为 -81.20 dB。本阶段跨配置可分辨候选为 -86.83 至 -81.04 dB。0.10 μm 配对的基模附加插损为 0.01905 dB，P3 仅高于实测噪声 7.59 dB，本配置的 10 dB 分辨线为 -88.42 dB。 整板交付包含 1024 路工程预算和敏感性范围。

- [实验报告](EXPERIMENT_REPORT.md)
- [FullWAVE 收敛](FULLWAVE_CONVERGENCE_REPORT.md)
- [求解器对照](BEAMPROP_FULLWAVE_COMPARISON.md)
- [交叉数据库](CROSSING_DATABASE_REPORT.md)
- [升降结构](S_BEND_FINAL_REPORT.md)
- [整板预算](BOARD_OPTICAL_PERFORMANCE.md)
- [方案对照](SCHEME_COMPARISON_REPORT.md)
- [CPU 与内存](CPU_RESOURCE_REPORT.md)
- [复现说明](REPRODUCTION.md)
- [文件索引](MANIFEST.json)
