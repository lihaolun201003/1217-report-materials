# 用冻结数据复核本实验

[项目入口](README.md) · [离线验收结果](evidence/audit/acceptance.json) · [停派审计](evidence/dispatch_audit.json) · [脚本分工](scripts/README.md)

本页只使用已存资料做核对、解码和制图。**所有命令都不需要启动 BeamPROP、FemSIM、FullWAVE 或新的光场传播作业。** 不需要恢复队列，也不需要原生授权。原始求解可追溯到本机记录，但没有原始磁盘时只能复核库内提供的证据。

## 1. 工作目录与文件完整性

从包含本实验的完整仓库版本开始，进入 `experiments/RSoft_SPATIAL_BEND_LOSS_AND_OPTIMAL_ROUTING_1024/`。本页命令使用 PowerShell，也可逐条在相应目录运行 Python。建议 Windows 使用较短的检出路径，并确保 Git 允许长路径。不要关闭 Python 断言。

~~~powershell
python -B -I -S scripts/release_files.py --check
python -B -I -S scripts/verify_local.py
python -B -I -S scripts/verify_inputs.py --git
python -B -I -S scripts/export_design.py --check
~~~

这四项校验只需 Python 3.10 以上的标准库。第三项还需 Git 能找到历史提交。若下载的是无 Git 历史的完整源代码压缩包，第三条省略 `--git`，仍会核对工作文件与登记的 Git 对象身份。各项范围如下。

| 入口 | 复核内容 |
|---|---|
| [release_files.py](scripts/release_files.py) | 将本目录文件集合、原始字节、长度与 `MANIFEST.json`、`SHA256SUMS.txt` 逐个比较。清单不列自身及校验表，校验表覆盖清单并排除自身。忽略 Python 字节码目录。多出文件也会报错 |
| [verify_local.py](scripts/verify_local.py) | 只读三个本机相对路径索引，检查名称、重复、计数、大小与摘要格式。共 206,414 条逻辑路径，126,724,616,265 字节。缺少原盘时不会假设原盘仍符合这些哈希 |
| [verify_inputs.py](scripts/verify_inputs.py) | 从 11 个历史目录读回 21,790 个文件，对照基线 `c37f8409a7f8e0e10df1ace85540351eb6646eff`。4 个历史 Markdown 文件允许工作区 CRLF 与仓库 LF 的已知转换。`--strict` 仅适合与研究机换行方式完全相同的签出 |
| [export_design.py](scripts/export_design.py) | 从 24 份历史输入和 9427 个完整路径标识重建 74 份三维几何，按 SHA-256 逐份比对，同时恢复 151,552 条双口径预算。只检查重建，独立距离和整数证明见第 3 节 |

只下载本实验目录时仍可运行前两项、查看报告、打开交互页和独立查询 v3.0。重建几何还需要同级 `ZERO_CROSSING_1024` 的历史文件。完整数值验收与重画图件请保留同级实验目录。

## 2. 直接取得某个最优方案

~~~powershell
python -B -I -S scripts/export_design.py --list
python -B -I -S scripts/export_design.py --check O2
python -B -I -S scripts/export_design.py O2 "$HOME/spatial-O2"
python -B -I -S scripts/export_design.py Q1779 "$HOME/spatial-Q1779"
python -B -I -S scripts/export_design.py R4 "$HOME/spatial-R4"
~~~

每条导出命令都要求新的目标目录，且目标在本实验外。输出为三维路径 `routes_ramp.json`、逐路分量 `per_route_loss.csv` 和保留版本、证书目标及文件哈希的 `summary.json`。此前沿解码不调用路径搜索。它会检查原始板、局部编号、路径摘要、端口顺序、通道数、升降数和逐路计价身份。

三维路径以 mm 为长度单位。承载复杂弯道的 `through_ramp_board_v1` 等格式不能直接当作旧 G3 加工指令。线弧互换的适用范围见 [G3 核对](12_robustness/G3/README.md)。原始认证板与 O0 的摘要必须都是 `2085cb2507fa1202e3116ccbefea6fbcb6d74416edb3a10d66e3b21960f5d624`。

## 3. 独立复算、几何与证明重放

数值参考环境为 Windows x64，Python 3.10.11。推荐使用放在本实验外的虚拟环境。[依赖版本](scripts/requirements.txt)同时列出绘图与 PDF 包。下面以全新环境为例，已有匹配的环境时可直接用相应 Python。安装依赖时需要能获取相应软件包，数据复核本身离线执行。

~~~powershell
python -m venv "$HOME/spatial-review-env"
$review = "$HOME/spatial-review-env/Scripts/python.exe"
& $review -m pip install -r scripts/requirements.txt
& $review -B scripts/acceptance.py
& $review -B scripts/acceptance.py --full
~~~

验收程序将计算缓存指向临时目录。默认只做范围与预算核对。完整运行增加独立数值、几何和整数重放，成功时最后一段为 `passed proof`，其中 `nonzero_gaps` 为 0。也可以单独运行其中一步。

~~~powershell
& $review -B scripts/acceptance.py --only numeric
& $review -B scripts/acceptance.py --only geometry
& $review -B scripts/acceptance.py --only proof
~~~

| 部分 | 预期证据 |
|---|---|
| 范围 | 32 个停派队列，947 项取消，15 份自然结束记录，零新增启动。检查 v3.0、原板、成本及证书的依赖哈希 |
| 预算 | 9427 份候选成本，276 份有保护计价。74 份解的两套逐路分量、均值、分位数、极值与标准差可从选择表重算 |
| 数值 | 2583 次实际调用，619 主配对及 10 补充配对。独立读回光场证据和 12 份历史板的 24,576 条预算，核对 27 套串扰掩码 |
| 几何 | 全部原始中心线复核。62,871 对互斥、1,847,648 种共选组合，74 份解均通过。O6 另查 1,047,552 个有向对的工程压力条件 |
| 证明 | 1778 次升降下界、74 份目标收据、R4 两棵树，114 组次数和峰值上限以及 53 个非支配三元组。逐项回读 32 个 R4 情景并排除缺项 |

[验收代码](scripts/acceptance.py)核对归档解与上下界，不要求浮点求解器再次选中同一份并列最优几何。[数学说明](11_loss_aware_milp/README.md)解释约束、证书单位、取整误差及为什么冲突松弛可以提供有效下界。模型、局部精度与实际工艺仍受各自证据范围限制。

## 4. 查询 v3.0 及追溯局部结果

~~~powershell
python -B -I -S 08_optical_database_v3/RSoft_7um_1310nm_OpticalDB_v3.0/optical_model.py --verify
python -B -I -S 08_optical_database_v3/RSoft_7um_1310nm_OpticalDB_v3.0/optical_model.py 08_optical_database_v3/examples.jsonl
~~~

发布标识为 `e9629879503dfdd9ee49d91f2e7c95dfa7af3d15cdacd8f13f3315b8c0c18379`。若示例包含域外请求，接口会保留已完成的逐条结果并返回 2。请求格式和拒绝规则见[接口说明](08_optical_database_v3/README.md)。

以第 637 路为例，在 [Z2177 使用记录](01_geometry_extraction/occurrences.csv)找到倾斜双弧 `9d53944a25b629bbaaf6`，再按 `id`、精度和功率口径核对[几何](geometry_inventory.csv)、[原生配对](03_real_geometry_simulations/beam_pairs.csv)、[分级](numerical_convergence.csv)、[配对目录与原始文件](evidence/audit/all_pairs_join.csv)及[传统对照](14_tables/local_pairs.csv)。X 档与 F 档两组数值不可混用。

## 5. 图件、PDF 和逐路查看

~~~powershell
& $review -B scripts/replay_figures.py 16 20
& $review -B scripts/replay_figures.py
& $review -B scripts/pdf_delivery.py --check
~~~

[绘图重放器](scripts/replay_figures.py)调用最终绘图入口，数据来自仓库内已保存的计算表、场和几何文件。所有图件默认写入临时位置，程序结束后清理。加 `--out "$HOME/spatial-plots"` 可把结果保留在新的外部目录。按编号取图会连同同一脚本的其他图一起生成。完整运行会再核对 PDF、PNG、表头、数据与附带的 6 张分析表。

参考机使用 Microsoft YaHei。绘图还可识别 Noto Sans CJK SC、思源黑体或 SimHei。不同字体和渲染器可能改变图像摘要或造成文字超出页面。以[图件复现结果](evidence/audit/figure_replay.json)与[索引](13_figures/index.csv)区分数据一致和文件字节一致。参考机两者均为 49/49。

[交互页](15_final_report/route-viewer.html)可直接下载后离线打开，不需要运行服务器。重排报告的源文件、字体设置和输出位置见[程序说明](scripts/README.md)。报告的原始出版物和每张独立矢量图都已经随库提供。

## 6. 仅在持有本机原始归档时核对原盘

本机原始目录按环境变量 `SP3D` 引用。下列命令仅在该变量指向实际留存文件的根目录时使用。它不写入原始目录，不读取未登记的求解器授权或机器配置。

~~~powershell
python -B -I -S scripts/verify_local.py --root "$env:SP3D" --workers 6
~~~

程序只读取 [原生索引](evidence/native_files.csv.gz)、[辅助索引](evidence/auxiliary_files.csv.gz)与[单列的 R4 文件](evidence/supplemental_inventory.csv)中的相对路径。按文件检查字节数、修改状态和内容摘要。原盘校验与公开版本的库存校验分开，硬链接按逻辑路径计数。[原始证据说明](evidence/README.md)记录中断、拒收、控制器退出与路径替换。

[研究机原盘读回结果](evidence/audit/local_readback.json)固定了三份索引和复核程序的 SHA-256。该检查与[公开版完整验收](evidence/audit/acceptance.json)分别记录。
