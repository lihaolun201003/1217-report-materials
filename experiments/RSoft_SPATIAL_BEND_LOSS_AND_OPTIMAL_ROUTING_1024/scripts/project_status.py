"""Report observed counts, declared denominators and explicit gaps after dispatch ended.
Verification checks the recorded coverage and the missingness, without imposing
completion of cancelled trials or treating table rows as scientific validity.
"""
from common import *
from collections import Counter
G='01_geometry_extraction'
REAL='03_real_geometry_simulations'
BP=REAL+'/beam_pairs.csv'
SW='04_parameter_sweep'
NUM='05_numerical_convergence'
ATM='06_physical_mechanism'
FIT='07_loss_model_fitting'
XT='10_crosstalk_validation'
MILP='11_loss_aware_milp'
ROB='12_robustness'
V3='08_optical_database_v3/RSoft_7um_1310nm_OpticalDB_v3.0'
QA='evidence/audit'
def count(path):
    if path.suffix=='.csv':
        with path.open(encoding='utf-8-sig',newline='') as f:return sum(1 for _ in csv.DictReader(f))
    return 1
def index(strict=False):
    table=[];issues=[]
    def m(no,label,p,n,unit,note,fun=count,*,expected=None,state='已归档'):
        path=ROOT/p
        if expected is None:expected=n
        c=fun(path) if path.is_file() else None
        if c is None or c!=expected:
            issues.append((label,c,expected));state='待核对'
        elif expected!=n and state=='已归档':state='部分完成'
        table.append(dict(phase=no,task=label,output_state=state,observed=c,denominator=n,
            unit=unit,interpretation=note,evidence=p,sha256=sha(path) if path.is_file() else None))
    nr='numerical_convergence.csv'
    cert='optimality_certificate.json'
    def hits(fn):return lambda f:sum(bool(fn(r)) for r in cread(f))
    m(0,'基线输入','00_baseline_audit/file_index.csv',21790,'文件','历史输入已核对工作区与 Git 对象')
    m(0,'旧数据复用','00_baseline_audit/historical_jobs.csv',2310,'记录','输入记录含诊断与重复项，不等于独立试样数')
    m(0,'垂直升降旧监视器复算','00_baseline_audit/v1_field_replay.csv',10,'高度','只复核 v1 口径，主数据库另建')
    m(1,'真实使用记录','geometry_inventory.csv',317,'次','同一几何在不同板上分别计数')
    m(1,'组合件和对照',G+'/centerlines.json',184,'件','173 个空间件，11 个传统对照',lambda p:len(jread(p)))
    m(1,'候选映射',G+'/route_library.csv',9427,'路径','沿用已去重的完整路径库')
    m(1,'同位姿对照',G+'/matched_endpoints.csv',11,'对','3 个 E 和 8 个 F 分别对传统 D')
    m(2,'原生折射率截面',NUM+'/native_planes.csv',367,'截面','核对位置、宽度和弯曲梯度')
    m(2,'界面检查',NUM+'/joint_index.csv',63,'截面','跨接头检查，不在中点重新发射')
    m(2,'激励负对照',NUM+'/excitation_tests.csv',11,'配置','进程成功与正确激励分别判断')
    m(3,'普通双圆弧',REAL+'/vertical_laboratory.csv',10,'高度','独立笛卡尔波导与直导配对')
    keyset=set(jread(ROOT/G/'centerlines.json'))
    for tier,c in zip('CMFU',[53,184,57,53]):
        m(3,'真实试件及对照 '+tier,BP,184,'件','冻结时的原生试件数，不计重复求解与参考。各级覆盖分列，未派发项目取消',
          lambda f:len({r['id'] for r in cread(f) if r['id'] in keyset and r['tier']==tier}),expected=c)
    m(3,'优先组四级覆盖',nr,49,'件','17 个 Z1778 组合件、Z2177 的 21 件及 11 个 D 均有四级数据',
       hits(lambda r:r['scope']=='fund' and r['priority']=='True' and all(r['bpm_'+t+'_db'] for t in 'CMFU')))
    m(3,'转弯升降逐件对照','14_tables/real_devices.csv',98,'件与接收口径','49 件分别报告基模和三导模')
    m(3,'等位姿 E、F 工程扫描',SW+'/controlled_contrasts.csv',93,'对','FFT_F 基模配对，有独立谱元交叉核查',
       hits(lambda r:r['model']=='FFT_F' and r['scope']=='fund' and r['contrast']=='F-E'),state='工程模型')
    m(3,'等位姿原生扫描覆盖',SW+'/native_sweep.csv',186,'试件','分母为 93 对中的两臂。只有两个 F 结构 U 级锚点，未形成任何原生 E、F 配对',expected=2)
    m(3,'整路对等长直导',ATM+'/continuous_routes.csv',30,'算例与接收口径','15 个整路算例含补充记录。相同路线不同网格分别计数')
    def full_pairs(p):
        a=cread(p);seen={(r['board'],r['route_id'],r['tier'][-1]) for r in a}
        return sum(b=='Z2177' and ('Z2188',i,t) in seen for b,i,t in seen)
    m(3,'Z2177 与 Z2188 整路成对原生对照',ATM+'/continuous_routes.csv',16,'路线与网格','原拟 M 级 11 对和 F 级 5 对。现有单臂只作各自诊断，不替代整路对照',full_pairs,expected=0,state='未完成')
    m(3,'传统 D 连续与分项和',ATM+'/D_vs_block_sum.csv',22,'对与接收口径','11 个真实 D 整件读数与 C、B、C 相加模型对比')
    m(4,'收敛分级',nr,398,'件与接收口径','包含未收敛和候选项，15 个平面校准件单列在内',hits(lambda r:r['value_db']))
    for sc,caption,n in [('fund','基模',38),('guided','三导模',45)]:
        m(4,'优先组通过收敛筛选 '+caption,nr,49,'件','指所测网格的数值筛选，不代表达到实物精度',
          hits(lambda r:r['scope']==sc and r['priority']=='True' and r['status']=='converged_tested_grids'),expected=n,state='部分通过')
    m(4,'方向与偏振',NUM+'/symmetry/square_checks.csv',132,'对与接收口径','拟做 66 组标量、半矢量及重复试验',expected=54)
    m(4,'垂直方向',NUM+'/symmetry/vertical_with_late_350.csv',30,'高度与口径','5 个高度含后收回的 350 μm，另 5 个高度无反向实测',expected=15)
    m(4,'接收面外延',ATM+'/escape/trials.csv',15,'试验','复场交接、连续延长及吸收边界')
    m(4,'接收窗边界',ATM+'/escape/edges/balance.csv',16,'场','原端面及附加 6 mm 的边界对照，缺项排除',expected=7)
    m(5,'模型比较','model_validation.csv',120,'模型与组别','12 种方法，完成 3 类真实结构留出和两种口径。合成原生连续区域及边界评估未齐',expected=72)
    m(5,'整路预报有对应原生观察',FIT+'/propagator/full_route/comparison_coverage.csv',52,'模型与预报','两种模型各 26 项，各有 12 项观测，仅 7 个共同样本在两份预报后启动',
       hits(lambda r:r['timing']!='not_observed'),expected=24)
    m(5,'v3 部件库',V3+'/library.csv',13597,'条目','域外返回未知，低分辨正读数保留标记，平面缺 F 按声明的工程代价或排除处理')
    m(5,'独立安装测试','08_optical_database_v3/standalone_check.json',1,'报告','独立查询及损坏副本负对照')
    m(6,'历史整板统一复算','per_route_loss.csv',24576,'通道与接收口径','12 份板均不含未知串扰代价',state='工程预算')
    m(6,'整板统计','board_comparison.csv',24,'板与接收口径','每板 1024 路，分列线性功率与 dB',state='工程预算')
    m(6,'冻结核对','09_board_evaluation/optical_gate.json',1024,'通道','核对 Z1778 及 v3 后才进入优化',lambda p:jread(p)['verified_channels_Z1778'])
    m(6,'整路相位试验',QA+'/phase_history.json',2,'传播模型','条件相位扰动，独立双向运算复核',lambda p:len(jread(p)),state='工程模型')
    m(7,'有向串扰筛查','crosstalk_coverage.csv',27,'设计标识','各有 1024 × 1024 压力矩阵及有效掩码，O0 与 Z1778 同板',state='工程模型')
    m(7,'原生空间近邻',XT+'/native_local_probes.csv',20,'局部试验','低于底噪不给出实测端口值')
    m(7,'局部端口与空白对照',XT+'/modal/local_margins.csv',24,'站点与配置','两组局部邻接对照，多位置与四种设置')
    m(7,'Z1778 完整端到端串扰','crosstalk_coverage.csv',1047552,'有向对','分母为 1024 × 1023。无有效完整端口对，累计物理串扰未知',
       lambda p:int(next(r for r in cread(p) if r['board']=='Z1778')['direct_native_resolved']),expected=0,state='未知')

    m(8,'主对照 O0 至 O7','milp_comparison.csv',8,'方案','O0 为原板。O6 只约束成对工程压力，O7 为压力上端预算',state='有限库已验证')
    m(8,'排除平面缺 F 的对照',MILP+'/exclusion_results.csv',5,'方案','排除 276 条路线，保留 9151 条',state='有限库已验证')
    m(8,'峰值情景限制',MILP+'/ceilings/results.csv',4,'方案','R0 至 R3。R3 保留局部工艺数据齐全且无平面保守代价的子库',
       hits(lambda r:r['board'].startswith('R')),state='有限库已验证')
    m(8,'升降与均值前沿','pareto_front.csv',38,'非支配点','1778 至 1815 每个整数上限都有上下界',state='有限库已验证')
    m(8,'升降、均值和峰值',MILP+'/three_objectives/cap_grid.csv',114,'上限组合','38 个升降上限，3 个峰值上限，53 个非支配三元组',state='有限库已验证')
    m(8,'最优性与独立几何',cert,74,'解记录','O0 几何次数证明与 73 个有限库条件求解，整数口径与局限见证书',lambda p:len(jread(p)['groups']),state='有限库已验证')
    m(8,'固定次数的最低收益',MILP+'/robust32/scenarios.csv',32,'情景','R4 对峰值逐项设限后优化所有情景的最小平均改善。两棵证明树独立复核',state='有限库已验证')
    m(8,'原始曲线互斥复核',QA+'/distance_validation.json',62871,'对','独立三维解析支撑函数法，同时核对 74 个解的所有共选路径对',
      lambda p:jread(p)['forbidden_pairs']['confirmed'],state='有限库已验证')
    m(9,'制造压力试验',ROB+'/board/identity.json',20,'设计标识','含相同的 Z1778 与 O0。扰动是假设，非加工公差',lambda p:len(jread(p)['boards']),state='工程模型')
    m(9,'局部工艺整板变化',ROB+'/board/process_coverage.csv',200,'设计与情景','每板十项。缺数据时剔除该板该情景的整板结论',
       hits(lambda r:r['full_board_reported']=='True'),expected=81)
    m(9,'扩展线弧格式',ROB+'/G3/decoder_audit.csv',27,'设计标识','独立解码恢复端口、切向和弧长，含故意损坏的负对照')
    m(9,'旧 G3 完整认证',ROB+'/G3/compatibility.csv',27,'设计标识','仅报告原生子集。Z8204 原始结构重读另列，不视为新板整板导入',
       hits(lambda r:r['full_G3_certified']=='True'),expected=0,state='未认证')
    m('QA','停派登记','evidence/stopped_queues.csv',32,'队列','含停止和暂停标记，原生及辅助计划均冻结')
    m('QA','显式计划核对','evidence/frozen_jobs.csv',1577,'去重计划项','947 项未启动已取消，616 项此前已尝试，14 项当时在途。另有串行在途项')
    m('QA','停派后自然退出','evidence/inflight_at_stop.csv',15,'进程','只回收实际已启动的任务，后续无新进程',hits(lambda r:r['end_utc']))
    m('QA','独立逐路核算',QA+'/independent_budget.json',1,'报告','重算覆盖、预算与主原生证据')
    m('QA','原生进程与文件索引',QA+'/native_index.json',1,'报告','核查原始文件收据，失败运行不删')
    m('QA','图集','13_figures/index.csv',49,'图','保留矢量版、位图、质量读回与数据来源')
    m('QA','报告',QA+'/report.json',88,'页','逐页渲染，检查目录、引用和跳转目标',lambda p:jread(p)['pages'])
    m('QA','离线逐路查看器','15_final_report/viewer_checks.json',4,'屏幕宽度','86 个设计标识，每个宽度 172 组对照',
       lambda p:sum(r['pass'] and r['pairs']==172 for r in jread(p)['results']))
    print(dict(Counter(r['output_state'] for r in table)),issues,flush=True)
    if strict:
        assert not issues,issues
        audit=jread(ROOT/'evidence/dispatch_audit.json')
        assert audit['sealed'] and audit['post_stop_launches']==0
        assert jread(ROOT/REAL/'supplement/scope.json')['complete_inventory']
    cwrite(ROOT/'EXPERIMENT_STATUS.csv',table)
if __name__=='__main__':index('--final' in sys.argv)
