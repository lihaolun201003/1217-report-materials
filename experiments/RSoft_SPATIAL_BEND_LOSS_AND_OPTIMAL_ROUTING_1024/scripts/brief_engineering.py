"""Traceable limits for cross-section, fabrication and legacy interchange."""
from brief_chapters import *
G3=ROB+'/G3'
def alignment(c):
    b=table(NUM+'/symmetry/square_checks.csv')
    vert=idx(NUM+'/symmetry/vertical_with_late_350.csv','id','scope')
    roll=table(ROB+'/roll/transport.csv')
    assert len(b)==54 and len(vert)==15 and len(roll)==56 and len({q['id'] for q in roll})==24
    c.title('对称与偏振','哪些旋转或镜像可以共用损耗','固定材料、边界、入射与接收定义。镜像几何时，还要核对截面标架、偏振轴和场模板的变换。')
    c.stripe('用于普通升降的上下对称近似有五个高度的直接数值对照。空间件仍逐几何登记。半矢量的两个偏振轴给出不同的输出，不能只凭半径或净高相同就合并。')
    c.section('普通双圆弧向上与向下')
    data=[['升降 / μm','基模差 / dB','三导模差 / dB','窗口差 / dB','出口镜像重叠']]
    for h in (50,100,200,350,450):
        key='V'+str(h)
        data.append([str(h),*[delta(vert[key,s]['end_delta_db'],8) for s in ('fund','guided','window')],n(vert[key,'fund']['bend_reflected_field_overlap'],9)])
    c.table([81,105,105,104,117],data,pt=9.6,height=21.5,emph=[4,5],after=7,
        notes='差值按反射算例减原算例。350 μm 为冻结后收录的补充证据，其余四组在冻结时已具备。其余五个高度只依据等方材料、居中方芯、标量激励和对称边界下的镜像关系复用。')
    c.section('标量、半矢量与偏振轴')
    a=[['试验','对照数','基模出口','基模沿程','三导模出口','三导模沿程']]
    for k,label in [('vector_scalar_M','标量与半矢量'),('axis_difference_M','两个偏振轴'),('vector_square','旋转或镜像')]:
        q=[v for v in b if v['test']==k]
        a.append([label,len(q)//2,*[n(max(abs(float(v[f])) for v in q if v['scope']==s),7) for s in ('fund','guided') for f in ('delta_db','peak_abs_db')]])
    c.table([106,55,87,87,87,87],a,height=22,pt=9.3,emph=[2],after=6,
        notes='表中均为最大绝对差，单位 dB。最后一行包含四对四分之一转角和两对镜像，按相应偏振变换比较。样本仅含实际完成的半矢量检查，未覆盖所有形状与偏振。')
    c.section('沿空间曲线改变方芯的姿态')
    c.paragraph('名义截面按平行移动标架传输。另一假设要求第一横向轴始终平行于板面，沿程旋转整个保留的谱元空间。24 个几何共 56 份数值记录，最大滚转角约 1.713°，两种约定下基模与三导模出口差最大约为 0.000103 和 0.000084 dB。',after=5)
    c.note('不包含实际写入应力、材料双折射或方芯的随机扭转。端面差较小也不能保证沿程各监视位置相同。')
    c.sources([('反向升降',NUM+'/symmetry/vertical_with_late_350.csv'),('偏振对照',NUM+'/symmetry/square_checks.csv'),('标架传输',ROB+'/roll/transport.csv'),('图 35',35),('图 40',40)])
def tolerance(c):
    f=ROB+'/board/'
    z=obj(f+'identity.json')
    q=idx(f+'process_board_summary.csv','board','scenario','scope')
    p=idx(f+'process_coverage.csv','board','scenario')
    assert z['reported_full_board_scenarios']==81 and z['requested_full_board_scenarios']==200
    c.title('工艺与波长','尺寸和折射率变化能否掩盖优化收益','各列为一次只改变一个量的假设试验。基准为 7 μm 方芯、折射率差 0.0065、1310 nm 波长。')
    c.stripe('Z1778 的折射率差减小 5% 时，局部模型给出的平均损耗增量为 0.016794 dB，超过 O0 到 O2 的名义改善。不同设计面对相同扰动时的差值须另作配对比较。')
    c.section('原板名义值加上同网格的变化量')
    a=[['假设变化','平均变化','峰值变化','单路最大绝对差','O2 覆盖','Q1779 覆盖']]
    for key,label in [('width','方芯边长'),('contrast','折射率差'),('lambda','工作波长'),('pitch','层间距'),('xy','板面尺度')]:
        v={'width':['6.75 μm','7.25 μm'],'contrast':['−5%','+5%'],'lambda':['1290 nm','1330 nm'],'pitch':['49 μm','51 μm'],'xy':['−0.1%','+0.1%']}[key]
        for i,sign in enumerate(['minus','plus']):
            k=key+'_'+sign;r=q['Z1778',k,'fund']
            a.append([label+'  '+v[i],delta(r['mean_change_db'],6),delta(r['change_of_max_db'],6),n(abs(float(r['worst_abs_change_db'])),6),
                      p['O2',k]['complete_routes'],p['Q1779',k]['complete_routes']])
    c.table([121,77,77,101,62,75],a,pt=9.15,height=20.6,emph=[3,4],after=7,
       notes='前三列变化值属于 Z1778，单位 dB。峰值变化按扰动板最大值减原板最大值。最后两列为其他板覆盖的路线数，分母均为 1024。计算基于标量 M 档的同源差分，未用变化量覆盖原始 v3.0。')
    c.section('只有完整配对才能给整板均值')
    c.paragraph('20 个方案标识与 10 种局部变化共 200 组，其中 Z1778 与 O0 是同一份基准。81 组覆盖全板，其余 119 组只给覆盖率与已得结果。O2 和 Q1779 各有三组完整。R3 的十组全部完整。',after=6)
    c.paragraph('中心线整体缩放用于识别风险，缩放后若违反半径、层距或端口条件，其光学数值不能作为替换设计。层间距从 50 增至 51 μm 时，原板最大几何坡度从 0.17518 增至 0.17869。',after=6)
    c.section('保留复相位的对照')
    c.paragraph('整路前向模型中芯宽、折射率差、波长各有两个方向，整体尺度仅有缩小 0.1% 在两档都具备。芯宽 7.25 μm 时，原板平均变化为 −0.010400 dB，局部差分给出 −0.006402 dB。整体放大的两档对照未完成。',after=5)
    c.sources([('局部变化',f+'process_board_summary.csv'),('缺项',f+'process_coverage.csv'),('整路估计',ROB+'/continuous/scenario_summary.csv'),('图 44',44)])
def interop(c):
    v=idx(G3+'/compatibility.csv','board')
    q=table(G3+'/decoder_audit.csv')
    assert len(q)==len(v)==27 and all(r['pin_test']=='True' for r in q)
    c.title('格式兼容性','几何可读，并不保证能交付旧 G3 工程','按历史原生格式的读取规则检查每条路线，再用独立的三维直线和有向圆弧表示复读完整设计。')
    c.stripe('原始 Z1778 可通过旧规则的只有 616 条。推荐的 O2 和 Q1779 各为 493 条。扩展格式保留全部几何，但不能据此宣称旧软件已能无损导入整板。')
    c.section('旧格式的可表达范围')
    a=[['方案','通过旧规则','不可表达','含扩展结构','含非 15 mm 平转','扩展复读']]
    for t in ['Z8204','Z2177','Z1778','O1','O2','Q1779','O3','O6','R0','R3','R4']:
        r=v[t];assert r['full_G3_certified']=='False' and int(r['partial_compatible'])+int(r['unrepresentable'])==1024
        a.append([t,*[r[k] for k in ('partial_compatible','unrepresentable','extended_route_count','non_R15_xy_route_count','advanced_line_arc')]])
    c.table([72,82,75,85,113,81],a,height=20.6,pt=9.1,emph=[3,5,10],after=7,
       notes='单位为路线。含扩展结构、非固定半径平转、传统升降序列不匹配等原因可以重叠。Z8204 的 1024 条仅表示原结构重读成功。')
    c.section('扩展格式保留哪些信息')
    c.paragraph('每段记录起止点。圆弧另存圆心、旋转轴、转角与半径，保留组合件边界和通道指纹。导出和回读均使用毫米，不把长坡压平，不向最近高度吸附，也不把非 15 mm 弧改写成固定半径。',after=5)
    c.paragraph('27 份设计各恢复 1024 路、2048 个端口和 20 个高度。相对原路径的弧长最大差小于 2.6 × 10^−13 mm。独立解码的端口位置误差小于 4.2 × 10^−10 mm。八项故意破坏单位、映射、方向、半径、切向、位置、类型或通道数的试验均遭拒绝。',after=6)
    c.note('上述误差衡量数字表示和浮点重建。正式交付需要目标平台支持、实际折射率分布、写入轨迹与偏振校准。通过子集不能拼成完整的零交叉 G3 成品。')
    c.sources([('兼容性',G3+'/compatibility.csv'),('独立解码',G3+'/read_line_arc.py'),('解码审计',G3+'/decoder_audit.csv'),('O2 扩展格式',G3+'/O2_line_arc.json.gz'),('旧格式子集',G3+'/O2_native_subset.json.gz')])
if __name__=='__main__':
    c=Book('engineering_check',True)
    for a in (alignment,tolerance,interop):a(c)
    c.save()
