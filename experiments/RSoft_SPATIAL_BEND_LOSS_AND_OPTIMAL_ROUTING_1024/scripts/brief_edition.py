"""Compose the final common Markdown and vector report. No optical or MILP calls."""
from brief_chapters import *
from brief_real import installed,pairs
from brief_science import scan,sites,convergence,generalize
from brief_mechanism import energy,vertical_cost,registration
from brief_evidence import phase,crossing,local_xt,stress_xt
from brief_budget import budget,boards,deltas,DB
from brief_drift import pressure
from brief_boundaries import history,xt_tail
from brief_milp import milp,method,front
from brief_options import triple,constraints,exclusions,robust
from brief_engineering import alignment,tolerance,interop
from brief_closure import guarantee,receipts
def decision(c):
    m=idx(MIP+'/all_statistics.csv','board','scope')
    a=[['设计选择','方案','升降','均值','P95','最大值','均值变化']]
    for k,label in [('O0','几何基准'),('O1','固定次数，均值优先'),('O2','固定次数，峰值优先'),('R0','22 种峰值限制'),('P1779','增加一次，均值优先'),('Q1779','增加一次，保持峰值'),('O3','不限制次数，均值优先')]:
        r=m[k,'fund'];base=m['O0','fund']
        a.append([label,k,r['lifts'],*[n(r[t],6) for t in ('mean_db','p95_db','max_db')],delta(float(r['mean_db'])-float(base['mean_db']),6)])
    c.title('结论与选型','升降次数最少，平均损耗仍有优化空间','1310 nm，7 × 7 μm 方芯。以下为 1024 条光路的基模损耗预算，单位 dB。')
    c.stripe('原始 1778 次方案平均损耗 0.804113 dB。保持升降次数不变，O2 可将均值降至 0.795522 dB，最坏通道从 1.427206 降至 1.394421 dB。若允许再增加一次升降，Q1779 能保持这一峰值并继续降低均值。')
    c.section('按设计约束选方案')
    c.table([119,57,47,72,72,72,78],a,height=22.7,pt=9.1,emph=[1,3,6,7],after=7,
        notes='末列均相对原始方案 O0。固定次数下的最小均值由 O1 达到。R0 保持各情景下的峰值不高于原板。数据完整的子库中，R3 优先名义均值，R4 优先 32 项中的最低收益。')
    c.section('局部器件有多大收益')
    c.paragraph('Z1778 有 11 件真正边转边升降的结构。按每件冻结时最细的可用网格，平均基模附加损耗为 0.15953 dB，单件范围 0.05689 至 0.27797 dB。在另一对历史板的 11 处同位姿对照中，8 处改善，3 处变差。',after=6)
    c.section('传统有交叉设计与零交叉设计')
    c.paragraph('相对原可变半径板，Z1778 的平均损耗降低 0.23586 dB，平均接收功率增加 5.47%。三维总长、平面弯与升降也同时改变。仅移除同层交叉所对应的平均损耗分量为 0.07797 dB。',after=6)
    c.section('最优性的边界')
    c.paragraph('结论限定在 9427 条完整候选及冻结的 v3.0 预测成本。主要设计和补充解均有上下界与几何复核。局部数值误差、长程模式干涉与加工公差可能改变实物排序。所有整板串扰的完整端口有效掩码均为空。',after=4)
    c.sources([('主要结果','FINAL_RESULTS_TABLE.md'),('整数证明','optimality_certificate.json'),('交互查看','15_final_report/route-viewer.html'),('图 18 前沿',18),('图 48 三目标',48)])
def scope(c):
    g=obj(MIP+'/basis.json');h=obj(BO+'/optical_gate.json')
    p=obj('evidence/dispatch_audit.json')
    assert g['release']==h['release'] and g['gate_utc']==h['utc'] and g['after_gate_utc']>h['utc']
    assert not p['post_stop_launches'] and p['plan_states']['cancelled_unstarted']==947
    if '--final' in sys.argv:assert p['sealed']
    c.title('审计与边界','同为 1778 次，如何确认用的是同一份设计','成本、升降次数与几何文件分别校验。数值冻结后，新增的在途结果一律进入补充对照。')
    c.stripe('以最终认证的 routes_ramp.json 为唯一原板。O0 与该文件逐字节一致。另从历史 24 份整板按路线摘要重建候选库和每一份解，禁止用同次数的其他布局替换。')
    c.section('关键文件指纹')
    data=[['资料','SHA-256，分两行显示']]
    for key,code in [('Z1778 几何',g['baseline_sha256']),('升降最优性证明',g['proof_sha256']),('v3.0 发布标识',g['release']),('候选成本表',g['costs_sha256'])]:
        data.extend([[key,code[:32]],['',code[32:]]])
    c.table([140,364],data,pt=9.65,left=(0,1),height=18.5,emph=[1,2,5,6],after=7)
    c.section('停止派发与成本冻结')
    c.paragraph('研究范围调整后，停止全部新增光学求解、补点、对照和重试。32 个队列登记停止。显式计划去重后共 1577 项，其中 947 项尚未启动并取消，616 项已有尝试不重试，14 项已在运行。另有 1 个串行在途任务，合计 15 个进程均已自然结束。停派后新增求解为零。',after=6)
    c.paragraph('2026 年 12 月 13 日 03:02:56 UTC 停派，03:09:53 完成成本和 Z1778 双口径逐路核对，03:11:18 建立优化输入。冻结后仅使用已有光场、监视器、历史记录及其派生工程模型。后续回收结果不回写发布版。',after=6)
    c.section('如何理解报告中的证据')
    c.paragraph('原生记录表示运行了相应光学程序。独立标量传播与谱元预测单独列示。器件曲线的物理近似、网格收敛、入射历史和窗口大小分别标注。全板损耗是部件预算，串扰另列。统计表中的未知项和有效性掩码用于不同问题。',after=5)
    c.note('历史审计核对 21,790 份输入、2310 条历史作业记录。历史路径库和 v1、v2 保持原样。停止清单的计数单位是计划项，原生台账的单位是实际尝试。')
    c.section('哪些计算没有纳入')
    c.paragraph('停派时未启动的补点、重试和对照均已取消。没有完整结果的情景只报覆盖，单臂记录不替代成对数据。模型预报与原生观测分栏保存，收敛和有效性按每种接收定义分别处理。',after=4)
    c.sources([('基线校验','evidence/audit/baseline_readback.json'),('派发记录','evidence/dispatch_audit.json'),('冻结版本',DB+'/release.json'),('整板核对',BO+'/optical_gate.json'),('成本来源',MIP+'/basis.json')])
def conclusion(c):
    c.title('证据与决策','哪些结论可以写进论文','建议把原生局部数值、整板工程预测、离散优化定理与尚待验证的器件性能分开表述。')
    c.stripe('结论最强的部分是可重复的几何与整数证明。局部光学足以排除按升降次数统一定价的假设，但目前无法据此确定成品隔离度、实测插损或良率。')
    c.section('有直接记录或可复核证明')
    c.paragraph('原板 Z1778 的平均基模、P95、最坏损耗为 0.804113、1.182587、1.427206 dB。与 Z8204、Z2993、Z2177 相比，平均预算分别降低 0.516719、0.115990、0.033836 dB。真实中心线逐段复核，传播项单独为 0.615511 dB。',after=6)
    c.paragraph('11 对真实器件的基模附加损耗均值由 0.17457 降至 0.11013 dB。93 对等位姿合成样本中，独立标量和谱元计算均倾向于倾斜双弧。若端点锁定、预留长度不足或有邻路限制，须按原位可行性和整路结果决定。',after=6)
    c.paragraph('固定次数可改善均值，也可改善峰值。放宽一次后仍有更低损耗的已验证几何。当前有限库下，1815 次即达到最低均值，O3 同时达到最小峰值。名义峰值优先选 O2。若限制多情景峰值，可选 R0，另有 32 个情景均完整的 R3 与 R4。',after=6)
    c.section('仍然不能确定的量')
    c.table([125,390],[['事项','证据缺口与影响'],['整板串扰','完整端口对无有效观测，不能给出最坏累计实物值。'],
       ['整路相干效应','已有整路样本与部件预算不一致，部分路径对网格高度敏感。'],
       ['全域原生扫描','仅两个合成 F 锚点，未形成合成 E、F 成对原生扫描。'],
       ['制造与封装','仍缺实测折射率、加工误差分布、耦合条件和批次数据。'],
       ['原生工程','扩展曲线可复读，旧 G3 接口仍有不可表达路线。']],height=23.,pt=9.5,left=(0,1),after=7)
    c.section('结果使用建议')
    c.paragraph('论文中报告四级网格差和模式口径，避免用组合优化的小数位数表示测量精度。版图评审时把第 610 路、第 118 路、端口间距及接收空白对照列为关键检查项。离线查看器可逐路比较各设计、局部预算及近邻覆盖。',after=5)
    c.section('复核路线')
    c.paragraph('先按文件摘要确认输入版本，再按板名和通道号查逐路表。对优化方案还可以按候选序号查来源，重建全部路径、重放互斥与整数证明。图件附绘图数据与脚本，原始大场文件可按台账和本地相对路径定位。',after=4)
    c.sources([('阶段状态','EXPERIMENT_STATUS.csv'),('数据复核','evidence/audit/independent_budget.json'),('优化证书','optimality_certificate.json'),('复现入口','REPRODUCE.md'),('图集','13_figures/README.md')])
EDITION=[decision,scope,geometry,solvers,installed,pairs,scan,sites,energy,phase,vertical_cost,alignment,
    convergence,generalize,budget,crossing,boards,deltas,history,pressure,local_xt,stress_xt,xt_tail,
    milp,method,front,triple,constraints,exclusions,robust,guarantee,registration,tolerance,interop,receipts,conclusion]
if __name__=='__main__':
    b=Book('report' if '--layout' not in sys.argv else 'layout_check','--layout' in sys.argv)
    for f in EDITION:f(b)
    b.save()
