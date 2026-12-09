# variable_bend_radius_1024 — 1024 通道三维光波导可变弯曲半径与组合圆弧优化实验

本目录是独立实验工程，研究在 **1024 通道 / 20 个物理高度 / 冻结端口与层分配** 的三维光波导布线系统中，把固定 15 mm 弯曲半径推广为**可变弯曲半径 + 组合圆弧几何**的可行性、收益与代价。

> 基线：`COLD_START_20_HEIGHT_1024` 的 G4 chain-link-4 解，**1024/1024 布通、1283 次同层交叉、1221 个交叉线路对、总长 156597.221522 mm、最小三维间距 0.062212557 mm、最小弯曲半径 15.0 mm**，已通过冻结项目的独立验证器（PASS，0 violations）。
> 该基线**不是** 45° 交叉角合法解：最小交叉角 5.1538°，低于 45° 的交叉有 304 次。

## 一句话结论

* 把冻结基线的圆弧半径**简单放大是负结果**：R17.5 时 29 个主体不可布通、同一布通子集的交叉数从 1260 涨到 1691；R25 时 180 个主体失败、交叉数 2554。固定 15 mm 不是"被浪费的自由度"，而是当前几何族能被塞进 150×150 mm 板面的关键。
* 在**等预算局部搜索**下，可变半径策略可以把交叉数从 R15 固定策略的基线水平继续降低（见 `comparison.csv` 的 E2 段），但收益主要来自"在 15–22.5 mm 之间逐线路选择"，而不是"越大越好"。
* 组合圆弧（short-S 双弧对）在冻结基线中承担了关键的窄间距换道能力；E3 给出它在各半径下的精确可行域与可替代性统计。

完整结论、10 个问题的逐条回答与可复现命令见 [`report.md`](report.md)；实验规范见 [`SPEC.md`](SPEC.md)；基线审计见 [`baseline_audit.md`](baseline_audit.md)。

## 目录结构

```
variable_bend_radius_1024/
├── SPEC.md                    预注册实验规范（冻结变量、自由度、协议、指标、验证要求）
├── README.md                  本文件
├── baseline_audit.md          基线审计：权威基线、R15 在代码中的作用、可变半径支持面
├── report.md                  中文实验报告（10 个问题的逐条回答）
├── experiment_config.json     每次运行的生效配置
├── comparison.csv             全部实验臂 / 随机种子的统一指标汇总
├── per_route.csv              最终推荐方案逐条波导指标
├── radius_distribution.csv    最终方案圆弧半径分布（段级）
├── radius_distribution_body_level.csv  最终方案逐波导半径组合分布
├── crossing_stats.json        最终方案权威交叉统计（含逐层）
├── validation.json            全部最终候选的验证汇总（A 冻结验证器 + B 补充验证器）
├── routes_l3d.json            最终推荐方案的 1024 通道三维布线
├── final_scheme.json          最终推荐方案的身份与来源
├── 00_baseline_frozen/        冻结基线只读副本 + SHA256SUMS.csv（不得覆盖）
├── 01_audit/                  基线审计脚本与机读证据（inventory.json 等）
├── 02_engine/                 几何内核、move 语法、路由器、层分配退火、自检
│   ├── bootstrap.py
│   ├── selftest_geometry.py
│   ├── selftest_experiment.py
│   └── vbr/{geometry,patterns,tasks,router,experiment,layer_assign}.py
├── 03_experiments/            E1..E5 驱动脚本与逐臂结果
├── 04_validation/             独立验证器与候选验证记录
├── 05_figures/                11 张图（PNG+SVG+同名 CSV）与图索引
├── 06_reports/                报告生成脚本
├── 07_logs/                   运行日志
└── 99_manifest/               交付物汇总与清单生成脚本
```

## 环境与复现

```bat
:: 固定环境
set PY=C:\Users\lihao\Desktop\Graduation Project\OpticalWaveguideRouter2D\.venv\Scripts\python.exe
:: 可选：指定 rounter 代码根（默认已指向 OpticalWaveguideRouter2D）
set WAVEGUIDE_ROUTER_ROOT=C:\Users\lihao\Desktop\Graduation Project\OpticalWaveguideRouter2D
cd /d "C:\Users\lihao\Desktop\Graduation Project\work\1217-real-engineering-512\experiments\variable_bend_radius_1024"

:: 0) 基线审计（复算 1283/1221，核对冻结哈希）
%PY% 01_audit\extract_baseline.py

:: 0b) 几何内核自检（move 语法 100% 分解、R=15 往返 1110/1110、独立计数 1283）
%PY% 02_engine\selftest_geometry.py

:: 1) 固定半径扫描 R01–R08
%PY% 03_experiments\run_e1_fixed_radius.py --workers 12

:: 2) 可变半径策略 V0–V5（等预算、成对随机种子）
%PY% 03_experiments\run_e2_variable_radius.py --workers 16

:: 3) 几何结构 G0–G5（A：精确可行域；B：强制结构布线）
%PY% 03_experiments\run_e3_structures.py --workers 12

:: 4) 层分配 × 半径联合优化（弦冲突图 + 模拟退火，J0–J4）
%PY% 03_experiments\run_e4_joint.py --workers 16

:: 5) 交叉角约束 × 半径策略
%PY% 03_experiments\run_e5_angle_constraint.py --workers 12

:: 6) 图、验证、交付物清单
%PY% 05_figures\make_figures.py
%PY% 04_validation\validate_candidates.py
%PY% 99_manifest\build_deliverables.py
```

## 关键设计（为什么可比）

1. **只改平面主体几何**：1024 条连接、2048 个端口位置与方向、150×150×1 mm 玻璃、20 个物理高度（50 µm 节距）、层分配、扇出/升降结构（Z 方向完全冻结）、384 条人工 U 型/直达/多次升降硬约束全部冻结。可动的只有 **1110 个平面主体** 的几何；**1864 段冻结 lead** 作为同层障碍参与冲突检测。
2. **位姿精确闭合**：每个主体必须精确连接冻结的起点位姿 `(A, dA)` 与终点位姿 `(B, -dB)`。move 语法 `L/Q/S/H` 的直线长度由线性方程组精确求解（2 个位置方程 + 弧段决定航向），位置/切线连续性由构造保证并逐段复核。
3. **与基线完全相同的交叉定义**：复用冻结的 `four_side_1024.d56.index.D56Index`（strict 策略）作为同层合法性门与交叉计数，因此"1283"这个口径在整个实验中不变；另外用独立实现的解析相交/夹角程序复算，两者在基线上都严格得到 1283。
4. **不静默回退**：固定半径实验中某主体在该半径下无解时报 FAILED，绝不自动退回 15 mm 后再记作该半径成功。
5. **等预算 + 成对种子**：所有可变半径策略的随机搜索使用相同的候选预算、候选池、轮数与相同的种子集合，并记录真实评价次数。
6. **双重独立验证**：(A) 冻结项目验证器 `four_side_1024.xyzrouter.validate_xyz`；(B) 本实验从零实现的 11 项补充验证器（含可变半径与混合半径的补充规则）。

## 重要限制（不得越过）

* 没有经过 RSoft/实验标定的**弯曲半径—损耗 dB 曲线**，因此本实验只报告几何代理指标 `J_kappa = Σ|θ_i|/R_i`（以及长度、累计弯曲角），**不报告也不编造不同半径的 dB 损耗**；接口已预留在 `experiment_config.json` 与报告中。
* 1283 交叉基线、G5、本实验的多数方案**都不是 45° 交叉角合法解**；E5 给出各角度约束下的可行/不可行结果，违规方案永不标注为合法。
* E4 重新优化层分配后，弦交叉数只是代理指标，真实几何交叉始终用 D56 审计重算。

## 许可与引用

本目录只新增文件；`00_baseline_frozen/` 为只读副本，任何情况下不得覆盖既有工程与实验结果。引用的基线数字请注明来源 `COLD_START_20_HEIGHT_1024 / 08_G4_chain_link4`。
