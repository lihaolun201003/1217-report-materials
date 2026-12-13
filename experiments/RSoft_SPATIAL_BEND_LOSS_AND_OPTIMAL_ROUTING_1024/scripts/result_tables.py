"""Rebuild the compact result tables from the audited release only."""
import csv,json,math
from pathlib import Path
D=Path(__file__).resolve().parents[1]
M=D/'11_loss_aware_milp'
def read(f):return list(csv.DictReader((D/f).read_text(encoding='utf-8-sig').splitlines()))
def idx(f,*ks):
    a=read(f);r={tuple(x[k] for k in ks):x for x in a}
    assert len(a)==len(r)
    return r
doc=[]
def para(t):doc.extend([t,''])
def grid(head,rows):
    fmt=lambda r:'| '+' | '.join(map(str,r))+' |'
    doc.append(fmt(head));doc.append(fmt(['---',*(['---:']*(len(head)-1))]))
    for r in rows:assert len(r)==len(head);doc.append(fmt(r))
    doc.append('')
def n(x,p=6):return format(float(x),f'.{p}f').replace('-','−')
def part(r,s):
    k=['propagation','planar_bend','vertical_transition','skew_turn','through_ramp','long_ramp','crossing']
    v=[float(r[t+s]) for t in k]
    assert abs(sum(v)-(float(r['mean_db']) if s=='_mean_db' else 1))<1e-10
    return [*v[:3],sum(v[3:6]),v[6]]
def main():
    hist=idx('board_comparison.csv','board','scope');milp=idx(M/'all_statistics.csv','board','scope')
    assert len(hist)==24 and len(milp)==146
    for q in [*hist.values(),*milp.values()]:
        assert int(q['channels'])==1024 and float(q['db_coverage'])==1. and int(q['unknown_terms'])==0
    for s in ('fund','guided'):
        for k in hist['Z1778',s]:
            if k!='board':assert hist['Z1778',s][k]==milp['O0',s][k]
    proof=json.loads((D/'optimality_certificate.json').read_text(encoding='utf8'))
    assert len(proof['groups'])==74
    extra=idx('11_loss_aware_milp/robust32/comparison.csv','board','scope')
    for s in ('fund','guided'):milp['R4',s]=extra['R4',s]
    para('# 主要结果表')
    para('损耗以 dB 计，长度以 mm 计。基模和三导模合计采用相同的入射基模。下表给出冻结版本的整板预测，未包含未分辨的层间耦合、外部封装和加工散射。历史基线 Z1778 与 O0 的两种功率口径逐字段相同。')
    para('[研究报告](FINAL_REPORT.md) · [逐路数据](per_route_loss.csv) · [主优化统计](11_loss_aware_milp/all_statistics.csv) · [R4 统计](11_loss_aware_milp/robust32/comparison.csv) · [三目标前沿](11_loss_aware_milp/three_objectives/pareto.csv) · [图集](13_figures/README.md)')
    order=['G4','variable_radius','G5','G6','G7','Z8204','Z2993','Z2188','Z2177','Z2170','Z2015','Z1778']
    opts=['O0','O1','O2','P1779','Q1779','O3','O4','O5','O6','O7','R0','R1','R2','R3','R4','E1','E2','E3','E4','E7']
    for title,keys,pool in [('十二份历史设计',order,hist),('目标设计及敏感性对照',opts,milp)]:
        para('## '+title)
        para('基模均值变化按当前设计减 Z1778 计算。负数为损耗降低。峰值为全板最大基模损耗。')
        rows=[]
        for t in keys:
            q=pool[t,'fund']
            rows.append([t,q['crossings'],q['lifts'],n(q['mean_length_mm'],3),n(q['mean_db']),n(q['p95_db']),n(q['max_db']),q['worst_route_id'],n(float(q['mean_db'])-float(hist['Z1778','fund']['mean_db'])),n(pool[t,'guided']['mean_db'])])
        grid('方案 交叉 升降 平均长度 基模均值 P95 峰值 最差路 均值变化 三导模均值'.split(),rows)
    para('全部条目的预算覆盖率均为 100%。其含义是查询到已登记估计值或明确的压力计费，不能推断全部项都已收敛。E 组排除 276 条含平面细网格缺项的路径。R3、R4 只使用 32 个情景齐全、各情景峰值不超过 O0 的选项。')
    para('## 损耗分量与压力区间')
    para('空间项为倾斜双弧、长坡和穿弯长坡的合计。压力区间采用名义传播系数。完整分量、占比及传播率变化见[历史表](board_comparison.csv)和[优化表](11_loss_aware_milp/all_statistics.csv)。')
    rows=[]
    for t in order+['O1','O2','P1779','Q1779','O3','O6','O7','R0','R3','R4']:
        q=(hist if t in order else milp)[t,'fund']
        rows.append([t,*[n(x) for x in part(q,'_mean_db')],n(q['mean_pressure_lo_db']),n(q['mean_pressure_hi_db']),q['n_routes_unconverged']])
    grid('基模 传播 平面弯 普通升降 空间项 交叉 下端 上端 涉及未收敛的路线'.split(),rows)
    grid('基模占比 传播 平面弯 普通升降 空间项 交叉'.split(),
        [[t,*[n(100*x,3)+'%' for x in part((hist if t in histkeys else milp)[t,'fund'],'_share')]] for histkeys in [order] for t in ['variable_radius','Z8204','Z1778','O2','Q1779','O3']])
    para('## 离散最优性与单位')
    rows=[]
    for t in opts:
        r=proof['groups'][t]['result'];assert r['integer_lower']==r['integer_upper'] and float(r['gap'])==0
        label={'O0':'次数','O1':'固定均值','O2':'固定峰值','O3':'均值','O4':'峰值','O5':'均值 + 0.1 峰值','O6':'带约束工程分','O7':'上端均值'}.get(t,'约束下均值')
        if t.startswith('E'):label='排除后'+{'1':'固定均值','2':'固定峰值','3':'均值','4':'峰值','7':'上端均值'}[t[1]]
        folder='robust32/R4' if t=='R4' else t
        if t=='R4':label='最大情景均值差'
        rows.append([f'[{t}](11_loss_aware_milp/{folder}/solution.json)',label,r['unit'],n(r['lower'],0 if t=='O0' else 9),n(r['upper'],0 if t=='O0' else 9),r['gap'],r['guarded_routes']])
    grid('方案 目标 单位 下界 上界 间隙 保守计费路线'.split(),rows)
    para('单路按十亿分之一 dB 量化。整数分子、分母及目标定义见[证书](optimality_certificate.json)。O2 和 O4 按峰值优先，再最小化均值。R1 固定最低名义峰值后，先将跨情景的最大劣化降至已证下界 0.022490048 dB，再优化均值。表中 R0 至 R3 与 P、Q 行展示约束下的均值界。R4 最小化 32 个情景下相对 O0 的最大均值变化，负值表示所有情景均有改善。最优性限定在相应的有限整数模型。')
    para('## 固定 1778 次的 32 情景对照')
    cond=read('11_loss_aware_milp/robust32/scenarios.csv')
    grid('方案 名义均值 最小平均降幅 最大平均降幅 限制情景 峰值上升数'.split(),
        [[t,n(milp[t,'fund']['mean_db']),n(min(float(a[t+'_mean_gain_db']) for a in cond),7),n(max(float(a[t+'_mean_gain_db']) for a in cond),7),
            min(cond,key=lambda a:float(a[t+'_mean_gain_db']))['scenario'],sum(float(a[t+'_peak_gain_db'])<0 for a in cond)] for t in ['R3','R4']])
    para('两个方案均采用 8318 条候选。R3 优先名义均值，R4 优先最小平均降幅。完整[逐情景表](11_loss_aware_milp/robust32/scenarios.csv)与[逐路变化](11_loss_aware_milp/robust32/R4/route_risk.csv)保留了限制情景和单路劣化。')
    para('## Z1778 的 17 个空间组合件')
    para('下表按成本冻结前最细档列值，另有[补充网格对照](03_real_geometry_simulations/supplement/late_grids.csv)。第 235 路冻结时为 X 档，之后在途 Z 档自然结束，基模附加损耗为 0.280058 dB。')
    x=idx('14_tables/real_devices.csv','board','route_id','scope')
    rows=[]
    for t,i,s in sorted(x,key=lambda v:int(v[1])):
        if t!='Z1778' or s!='fund':continue
        q=x[t,i,s];kind='E' if q['kind']=='skew_turn' else ('F' if q['simultaneous']=='True' else '直行长坡')
        rows.append([i,kind,n(q['height_um'],0),n(q['xy_angle_deg'],3),q['finest'],n(q['observed_db']),n(x[t,i,'guided']['observed_db']),n(q['propagation_db']),n(q['total_local_db'])])
    assert len(rows)==17
    grid('通道 类型 高差/μm 水平角/° 档位 基模附加 三导模附加 传播 基模局部合计'.split(),rows)
    para('## Z2177 对 Z2188 的 11 个同端点替换')
    rows=[]
    for q in sorted(read('14_tables/local_pairs.csv'),key=lambda r:int(r['route_id'])):
        if q['scope']=='fund' and q['grid']=='observed':rows.append([q['route_id'],q['family'],q['compared_tier'],*[n(q[k]) for k in ('traditional_db','spatial_db','delta_db','guided_change_db','propagation_delta_db','total_delta_db')]])
    assert len(rows)==11
    grid('通道 新结构 共同档位 原D基模 新件基模 基模差 三导模差 传播差 含传播基模差'.split(),rows)
    para('每对采用双方共同的最细已得网格，差值为新件减 D。成对原生比较限于局部件。另见[连续 D 与部件预算](06_physical_mechanism/D_vs_block_sum.csv)和[整路单臂观测](06_physical_mechanism/continuous_routes.csv)。')
    para('## 近邻风险与证据覆盖')
    a=read('crosstalk_coverage.csv');assert len(a)==27 and all(int(q['direct_native_resolved'])==0 for q in a)
    grid('方案 100μm内有向对 部分平行段 有效端口对 单对压力/dB 累计压力/dB 压力最大接收路'.split(),
         [[q['board'],q['within_screen'],q['parallel_partial_pairs'],q['direct_native_resolved'],n(q['stress_worst_pair_db'],3),n(q['stress_max_inbound_db'],3),q['stress_worst_victim']] for q in a])
    para('每份设计有 1,047,552 个非对角有向对。有效端口对计数为零表示完整端口串扰未知。工程压力采用假设功率和作用范围，线性域累加，不能当作实际串扰上限或测量结果。详见[局部证据](10_crosstalk_validation/README.md)。')
    (D/'FINAL_RESULTS_TABLE.md').write_text('\n'.join(doc)+'\n',encoding='utf8',newline='\n')
    print('report lines',len(doc))
if __name__=='__main__':main()
