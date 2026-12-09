# P6 原始文献和公式核对

- Baghsiahi、Wang、Selviah（2014），正文 §1.1、§2、图 5–8。853 nm 的 50 µm × 50 µm FR4 多模聚丙烯酸酯波导，模拟折射率 1.5560/1.5264。参考直波导与含多个交叉的波导作对照；发射光纤芯径 50 µm、NA 0.22。射线模型用全反射条件追踪，调整发射 NA 到 0.05 后才与实验量级相符。文中图件给出角度的单交叉损耗，单位 dB。无可移植到本次器件的角度插损闭式系数。[DOI](https://doi.org/10.1117/12.2039860) · [核对的原文](https://discovery.ucl.ac.uk/id/eprint/1434591/1/898807.pdf)
- Zauner 等（2005），正文图 1–2。从总插损对交叉个数的线性回归斜率得到单交叉 dB，截距吸收基线耦合与传播损耗。以 40 µm × 40 µm 多模 SU-8 波导及 800 nm 角度扫图作参照，25° 与 55° 具有明显不同的损耗，垂直交叉的损耗受其装置分辨度限制。角度关系没有给出可直接转用的通用指数或幂次。[DOI](https://doi.org/10.1088/1464-4258/7/9/001) · [核对的作者文本](https://www.researchgate.net/publication/231134766_High-density_multimode_integrated_polymer_optics)
- Bergmann、McCaughan、Watson（1984），作者报告耦合随 `cot(θ/2)` 周期变化。其器件为 1.3 µm 单模 Ti:LiNbO₃ 扩散波导，实验范围 0.3°–3.3°，结果按 TE 与 TM 报告为跨端耦合 dB。仅核对公开摘要，受限正文方程未作为本项目的拟合式。该现象为极小角度功率交换提供参考。[DOI](https://doi.org/10.1364/AO.23.003000) · [作者摘要](https://opg.optica.org/ao/abstract.cfm?uri=ao-23-17-3000)
- Johnson 等（1998），原文第 1856–1857 页。在垂直单模有腔交叉的对称性条件下，透射功率对**频率**呈洛伦兹峰，线宽随 `1/Q` 变化，特定光子晶体结构的串扰量级近似 `Q^(-2)`。原文以二维光子晶体和高折射率反差的设计展示条件。本项目为普通直波导交叉，未将频率响应等式作为角度损耗公式。[DOI](https://doi.org/10.1364/OL.23.001855) · [核对的作者原文](https://math.mit.edu/~stevenj/papers/JohnsonMa98.pdf)
- Fritsch 与 Butland（1984），局部形状保持三次 Hermite 插值的斜率公式。相邻割线斜率 `d[i−1]`、`d[i]` 异号或任一为零时，内部节点斜率为零。其他情形令 `w1 = 2h[i] + h[i−1]`、`w2 = h[i] + 2h[i−1]`，使用 `(w1+w2)/m[i] = w1/d[i−1] + w2/d[i]`。本项目取 `h` 为度，斜率为 dB/度。该公式用于 PCHIP 插值；它不证明局部峰值的物理性质。[DOI](https://doi.org/10.1137/0905021) · [实现与公式](https://docs.scipy.org/doc/scipy/reference/generated/scipy.interpolate.PchipInterpolator.html)
- Phillips 与 Roy（2014），Richardson 外推精度依赖离散误差处于渐近范围。该工作在 CFD 案例中阐明局部量、非渐近与振荡外推问题。多网格 FullWAVE 的端口、时间和入射重叠控制不足以确定渐近区，修正以有限的原生细网格为目标。[DOI](https://doi.org/10.1115/1.4027353)

P6 的 `1/sin(θ)` 用为几何启发的经验自变量。从直波导中心线量出的距离 `z` 在斜波导法向的投影为 `z sin(θ)`，宽度 `w` 的斜波导产生 `w/sin(θ)` 长的轴向几何重叠，单位 µm。将相对重叠长度写作 `u = 1/sin(θ) − 1`，以 dB 回归 `b + a u`。以原生数据检验这种简化；几何重叠公式不能推出损耗一定正比于交互长度，也不能决定外推至 0° 的行为。
