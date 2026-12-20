# 1024 通道三维光波导串扰复算

交付根目录下有报告、一个长表 CSV、七张独立的矢量图、数据库和本代码目录。实验采用 1310 nm、7 µm × 7 µm 方芯、芯层 1.5065、包层 1.5000。物理量、筛选条件和数值局限见报告。版本标识保存在数据库 release_info 表。

## 一、直接复核与重建图表

本机使用 Windows、Python 3.10.11 和微软雅黑。所有命令在 code 文件夹中用 PowerShell 执行。默认读取交付的 SQLite 和同目录下 11 个 NPZ。该模式无需 RSoft 许可，无需网络，也不启动原生求解。

~~~powershell
Set-Location -LiteralPath 'C:\Users\lihao\Desktop\Graduation Project\CROSSTALK_ONLY_1024_20261219\code'
python -B reproduce.py --verify-only
python -B reproduce.py
~~~

第一条 Python 命令只核验交付内容并在工作目录生成校样。第二条按数据库内容重新生成报告、图件、CSV，并复核全部交付物。只需数值与文件完整性检查时可加 --no-render 省略逐页导出校样。校样在 XT_SCRATCH 的 cache/proof_final 中。可使用 pdftoppm 或 PyMuPDF 渲染。程序不调用历史发布入口。

迁移机器时，应复制整个交付根目录。可用 Python 虚拟环境安装 requirements.txt 中的版本。本机额外 PDF 依赖在 XT_SCRATCH/deps，不修改系统包。字体目录可通过 XT_FONTS 指定，需要 msyh.ttc、msyhbd.ttc 和 arial.ttf。PDF 文件内已嵌入字体，阅读时无此依赖。

~~~powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -B reproduce.py --verify-only
~~~

## 二、从原始光场重算

完整来源在 paths_xt.py 中解析。原生数据保留在原实验和独立工作目录。清空或移动这些大文件不影响第一节的只读核验与重绘，但会影响原始场回放。

| 变量 | 默认位置或内容 |
| --- | --- |
| XT_PROJECT | 交付根目录的上一级，即本机桌面 Graduation Project |
| EXP | XT_PROJECT 下的 RSoft_2026_GPU_COMPLETE_OPTICAL_VALIDATION_1024 |
| XT_MODES | 原项目仿真目录下 g0.25_p24 的六个完整矢量本征模，精确路径见 paths_xt.py |
| XT_SP3D | 既有 1217-report-materials 工作树中的历史真实交叉几何，读取曲率与可用段长 |
| XT_SCRATCH | 用户目录 Documents\ChatGPT\Graduation Project 2\xt_work。本轮原生凭据和波场在 native，解析缓存与过程检查在 cache |
| RSOFT_BIN | 本机 Keysight PhotonicSolutions 2026 的 RSoft\bin |

在现有原始数据和已完成控制任务上，运行以下命令。它会更新当前交付根目录，因此希望保留本版文件时，应先在该目录的副本中操作，并设置 XT_PROJECT 指回历史实验所在的项目根。

~~~powershell
python -B reproduce.py --from-fields --workers 2
~~~

该命令检查历史来源，按需回读复场、从头组装有向矩阵和数据库。对未变的原始场复用带指纹的投影。原始波场回放可在新 XT_SCRATCH 中保存一份 native 目录副本，不复制 cache。历史任务目录、既有活动队列和旧发布断言均不改动。

仅在确实缺失本轮原生输出、使用已授权的本地 RSoft 2026 并明确需要重新求解时，可运行下列命令。它只提交本研究清单中的缺项。运行目录里若已有未完成或失败的求解，先保留原回执并检查错误，程序不会自动覆盖旧尝试。

~~~powershell
python -B reproduce.py --from-fields --run-native --workers 2
~~~

原生清单包含 9 对 FullWAVE 控制、10 对 BeamPROP 试件及 1 个 FemSIM 截面。GPU 采用已经验证的大域单任务档，按实测剩余显存、内存和提交额度准入。CPU 处理配对传播、模式和独立数值计算。native.py 记录控制日志和返回码，cpu_checks.py 校验求解器版本、输出与字段。367→196 的 28 µm 外扩截面首次受线程限制停滞。失败记录留在工作目录，数据库 native_failed_attempts 不计为成功证据。重算沿用相同输入，允许稀疏分解使用其请求的内部线程组。程序不注册定时任务。

## 三、如何读取数据和掩码

每板一个 NPZ，有向矩阵尺寸为 1024 × 1024。第一维是发射源，第二维是接收端。通道编号从 1 开始，NumPy 下标从 0 开始。主对角始终排除。所有功率矩阵都是线性比值。先使用 board_masks 中与该指标配对的布尔掩码，才可汇总或转换 dB。缺测单元不得视为零。

~~~python
from pathlib import Path
import numpy as np
import sqlite3

base = Path('../database')
con = sqlite3.connect((base/'XT_1024.sqlite').resolve().as_uri() + '?mode=ro', uri=True)
case = ('O2', 'combined')
field, mask = con.execute(
    'SELECT power, valid_for_scope FROM board_masks WHERE board=? AND method=?', case
).fetchone()
with np.load(base/'O2.npz', allow_pickle=False) as a:
    p, m = a[field], a[mask]
    i, j = 178-1, 391-1
    xt = 10*np.log10(p[i,j]) if m[i,j] else None
    rx = 10*np.log10(p[m[:,j],j].sum()) if m[:,j].sum()==1023 else None
    print('conditional', xt, rx)
con.close()
~~~

上例是指定压力情景的 178→391 和第 391 受端。要查原生绝对结果，将 combined 改为 native_abs。即使条件矩阵覆盖全部有向对，物理验收也须另查。

| 指标 | 含义 |
| --- | --- |
| native_abs、model_abs | 全链路绝对值，分别按原生与校准工程证据验收 |
| co_sem、co_checked | 共向平行段与前后程估计，后者还需通过局部模型灵敏度检验 |
| trace_s、trace_r | 两种弧长参数化共同通过的最近作用区，分别取源与接收端积分 |
| trace_s_all、trace_r_all | 包括未通过数值筛选的历史诊断，用于核对既有汇总 |
| sem_0、sem_1、sem_100 | 径向谱元情景中奇模占 0%、1%、100%，排除交叉对 |
| shallow、cross_local | G4 强耦合子集与全部交叉对的局部功率和 |
| combined | 非交叉对使用 sem_1，G4 交叉对使用 cross_local。两组有向对不重叠 |
| combined_path | 交叉按已登记距离系数计入传播衰减的敏感性情景 |
| common_sem | 四种主方案都没有交叉的同编号通道对子集 |
| same_no_counter | O0 与 O2 同时排除任一版有反向平行段的编号对 |
| matched_trace_s、matched_trace_r、matched_co | O0 与 O2 共同通过模型检验的同编号子集 |

可在 SQLite 中查看下列结果。

~~~sql
SELECT board,method,covered_pairs,covered_receivers,source,receiver,
       max_pair_db,max_rx_id,max_rx_db,mean_db,p95_db,p99_db
FROM principal_boards
WHERE method IN ('native_abs','model_abs','trace_s','combined');

SELECT key,port,mode,center_db,min_margin_db,mesh_max_db,aperture_change_db,
       plane_pass,grid_pass,qualified,absolute_xt_db,reasons
FROM primary_crossings WHERE angle=75 ORDER BY h,port,mode;

SELECT board,source,receiver,sense,co_db,co_checked_mask,trace_s_db,
       trace_joint_mask,counter_model_IN_to_IN_only_db,stress_1pct_db
FROM near_routes WHERE in_focus=1;
~~~

## 四、验收与复核入口

- sources.py 读取指定表并缓存，source_info 中记录来源和 SHA-256。数据库 raw_* 为历史资料摘录，原始版本的空值和发布状态不决定本版验收。
- fields.py 和 crossing.py 从端口复场与已测功率重建侧臂量。归一化使用同截面 P1 向内导模功率。跨网格、跨孔径、同偏振互易和完整绝对证据分开检验。
- cpu_read.py、proximity.py 复核 BeamPROP 接收场、FemSIM 超模子空间、实际几何与 50 µm 的长度及奇模条件。bridge.py 和 shallow.py 只求解已识别的低角度强交叉、镜像组与三个直线对照。
- board.py 建立有向矩阵、交叉事件和接收端统计。insights.py 做 699 路入口功率敏感性、反向平行对剔除与热点分解。gates.py 先验收单对，再判断整板是否可汇总。条件不满足时返回原因和空值，合格数量由数据决定。
- attachments.py 允许未来追加有测量指纹和计算记录的证据。本版不依赖额外手填判断。已计算的控制量不能被覆盖。
- database.py 生成 SQLite。results.py、summary_csv.py、figures.py、report*.py、pdf_layout.py 只从本版数据排版。verify.py 检查正反例、每个矩阵和口径、接收方向、线性分位数插值、CSV 空值以及 PDF 字体和页面范围。

CSV 的每行对应一个指标，单位与有效性单列。未达局部条件的仪器读数仅用于追溯。绝对量缺证据时数值单元为空。平均、P95 与 P99 既给接收端累计量，也为四个主方案分别列出有向对统计，二者分母不同。用证据表和检索键可追溯到本版 SQLite。
