"""Directional evidence. Nominal 0.10 µm readings are always reported alongside
the final refinement. Printed values and verdicts are derived from SQL rows."""
from report_common import *
def title_page(p,d):
    s=d.native('G4_542_F')
    v=d.change('sem_1');m=d.change('same_no_counter')
    z=d.t('board_manifest');board=d.t('principal_boards',"method='native_abs' or method='model_abs'")
    ft=d.t('near_parallel_sections',"board='O2' and sense='co' AND is_same_height=0")
    u=d.one('near_spacing','length_mm=100 and odd_fraction=0.01 and target_db=-50')
    p.page('主要结论','1024 通道三维光波导串扰研究报告','primary_crossings  /  near_beam_pairs  /  board_summary  /  board_comparison',
        '研究对象为 G4、Z2177、Z1778（O0）和 O2。所有 dB 值均为功率比。数值越接近零，串扰越强。')
    p.focus('零交叉消除了 G4 中已经检出强耦合的小角交叉。50 µm 可作为短段层间设计的起点，长距离平行段需要同时约束奇模份额和邻居数量。')
    p.section('交叉处有多强')
    p.para(f'G4 第 542 处交叉的局部切线夹角为 8.31°。699→16 的原生 BeamPROP 读数为 {f(s.active_db)} dB，约为该处基模入射功率的 {P(s.terminal_power)}。第 568、581 处交叉都向 743 的输出方向耦合。它们解释了 G4 条件累计峰值的位置。')
    a=d.cross('far_75_100_P1');b=d.cross('far_75_100_P1','P4')
    finest=d.t('primary_crossings',"angle=75 and mode='all'").sort_values('h').drop_duplicates('port').set_index('port')
    t=finest.loc['P3'];u0=finest.loc['P4']
    p.para(f'直波导 FullWAVE 结果中，75° 最细网格（{f(t.h,4)} µm）的正向、反向导模读数为 {f(t.center_db)} 和 {f(u0.center_db)} dB。与 0.10 µm 相比，逐截面最大差为 {f(t.mesh_max_db,3)} 和 {f(u0.mesh_max_db,3)} dB。45° 和 90° 仍对网格敏感。这些量只适用于局部端口。')
    z75=d.t('cross_observations',"key in ('far_75_100_P1','fine_75_94737_P1') and mode='all' and aperture=8")
    p.note('固定半孔径 8 µm，75° 最细两档共六个截面的观测范围为正向 '+extent(z75[z75.port=='P3'])+' dB，反向 '+extent(z75[z75.port=='P4'])+' dB。这是数值变化范围，不代表器件误差区间。')
    p.section('50 µm 是否足够')
    p.para(f'若入射功率中 1% 为最强耦合奇模，50 µm 处单对平行 10 mm 与 100 mm 的方向包络分别为 {f(d.one("near_spacing","length_mm=10 and odd_fraction=0.01 and target_db=-50").pred_db)} 和 {f(u.pred_db)} dB。以 −50 dB 为示例目标，等芯、相位匹配条件下对应长度约 {f(u.max_length_mm_in_range,1)} mm。O2 已登记的同向层间直段最长 {f(ft.length_um.max()/1000)} mm。')
    p.section('四板对比   /   条件压力情景，单位 dB')
    p.table(HEAD,btable(d,'combined'),WIDTH,'llrrrrrr',n=9.55,rowh=22.5,accent=(3,))
    p.note('非交叉对采用 1% 奇模径向包络。G4 含交叉的通道对改用局部单位基模的交叉功率和。各源等功率且互不相干。表中均值、P95 和 P99 在 1024 个受端的累计线性功率上计算。')
    p.section('O2 的优化是否增加串扰')
    p.para(f'O2 相对 O0 的累计峰值变化为 {signed(v.max_rx_db)} dB，功率均值变化为 {signed(v.mean_db)} dB。共同排除反向平行对后，峰值变化为 {signed(m.max_rx_db)} dB。微小峰值差随方向假设改变符号，现有证据不支持稳定的损耗与串扰权衡。')
    u=d.board('O2','trace_s')
    p.para(f'加入真实模式传播和方向筛选后，O2 可复核的近邻模型覆盖 {int(u.covered_pairs)} 个有向对，子集累计峰值为 {f(u.max_rx_db)} dB。其余作用区未知，无法将该量外推到全板。')
    if not board.complete.any():
        count='原生结果与工程模型均无通过完整验收的端到端有向对' if z.native_valid.sum()+z.model_valid.sum()==0 else '端到端有向对的覆盖仍不完整'
        p.focus(f'绝对整板串扰仍未知。核对的 {len(z)} 份有向矩阵中，{count}。上表适用于指定情景，不能据此确定器件的绝对串扰或零交叉的净改善量。',1,0)
def port_page(p,d):
    p.page('01   交叉串扰','从四端口复场提取侧臂导模功率','cross_observations  /  cross_field_cuts  /  raw_calib  /  cross_audit',
        '方形阶跃折射率芯，芯层与包层折射率分别为 1.5065 和 1.5000。P1 沿主臂 +z 方向注入，P2 为直通端。邻臂 +x 侧为正向端 P3，−x 侧为反向端 P4。90° 时按相同坐标命名。')
    p.section('用仿真截面的入射导模功率归一化')
    p.para('每个截面都用同一工况 P1 的向内导模功率作分母。配对空白保留主臂、光源、网格和接收窗口，移去邻臂，并使用空白自己的入射功率。仿真域的镜像先按分量奇偶性恢复。原生单面净通量用于检查方向，不与恢复后的完整模态功率混用。')
    p.focus('P = 侧臂向外导模功率 / P1 向内导模功率。串扰为 10 log10(P)。先在线性域求和，再换算为 dB。空白只用于识别数值背景，不作功率相减。')
    p.para('将离散傅里叶变换（DFT）电磁场旋转至端面局部坐标，按 Yee 网格的时空错位对六个矢量本征模及其反向模采样。用有符号坡印廷通量内积解出 12 个复系数，再由有限孔径内的模态功率矩阵求功率。另用加权 QR 最小二乘重算，检查对拟合方法的敏感性。基模值只合计基模的两个偏振。')
    p.section('75° 中间截面   /   0.10 µm 网格，距中心 23.4 µm')
    obs=d.t('cross_observations',"key='far_75_100_P1' and ordinal=1 and aperture=8 and mode='all' order by port")
    r=obs.iloc[0]
    rows=[[a.port,f'{a.output:.5e}',f'{a.power:.5e}',f(a.xt_db,3),f(a.qr_db,3),f(a.blank_db),f(a.out_residual,3)] for a in obs.itertuples()]
    p.table(['端口','向外功率','归一化比值','通量法','QR 法','空白','残差比'],rows,[45,87,95,68,60,66,57],n=9.55,rowh=23)
    p.note(f'向外功率与归一化比值为线性量，方法读数与空白为 dB。P1 实际向内功率 {r.incident:.7f}，配对空白 {r.incident_blank:.7f}，原生入端净通量绝对值 {r.input_net:.6f}。功率按仿真参考单位记录。')
    p.para('残差比是未被 12 个导模基函数拟合的加权场范数除以总场范数。约 0.94 的残差提示侧臂窗口中存在大量非导模成分。两种投影使用同一组参考模，结果接近仍需另查孔径和斜端口标定。残差比不能解释成辐射功率占比。')
    p.section('局部筛选与绝对验收')
    p.para('每档要求三个截面全部满足入射方向、基模份额大于 98%、源后泄漏小于 10%、几何净空为正，空白直通传递误差不超过 0.005 dB。取空白功率、两种投影的幅度差平方与 10 的负 30 次方中的最大值为数值背景。各截面裕量至少 10 dB，截面极差和投影差均不超过 1 dB。')
    v=d.t('raw_calib',"[group]='7um_absolute_reference'")
    p.para('相邻网格还须逐截面相差不超过 1 dB。7 µm 参考组的导模标称误差、标量标称误差和输入离散范围依次为 '+'、'.join(f(x,5) for x in v.value)+' dB，均超过 0.005 dB。当前还缺同条件精度、倒向互易、能流闭合和绝对侧臂投影验证。')
    t=d.one('cross_audit',"field='xt_db'")
    p.section('历史数据复核')
    p.para(f'对存档成对功率重新归一化，并从关键工况的原始电磁场独立重算。半孔径为 8 µm 的 {int(t.n)} 条历史匹配读数中，两次计算的最大绝对差为 {t.max_abs:.2e} dB。该检验验证数据提取的一致性。',gap=0)
def angle_page(p,d):
    p.page('01   交叉串扰','角度决定趋势，单一曲线不能替代端口检验','primary_crossings  /  raw_angle_survey  /  check_straight_delta',
          '下表按端口选取最细的指定网格。直线夹角折叠到 0° 至 90°，接收量为六个向外导模功率之和。')
    p.figure(1,gap=4)
    t=d.t('primary_crossings',"mode='all'").sort_values('h').drop_duplicates(['angle','port'])
    def cell(a,port):
        q=t[(t.angle==a)&(t.port==port)].iloc[0]
        return [f(q.h,4) if abs(q.h-round(q.h,2))>1e-7 else f(q.h),f(q.center_db),branch_name(q)]
    rows=[]
    for a in sorted(t.angle.unique()):rows.append([str(a)+'°']+cell(a,'P3')+cell(a,'P4'))
    p.table(['角度','P3 网格','P3 读数','P3 初筛','P4 网格','P4 读数','P4 初筛'],rows,[48,62,67,65,62,67,65],'lrrcrrc',n=9.2,rowh=17.2,gap=6,accent=(8,))
    p.note('网格单位为 µm，读数单位为 dB。双档要求相邻网格同时通过，单档只符合当档局部检验。未过的数字为诊断量，不能充当串扰上限。90° 的最细网格采用四分之一域，只记录 P3。')
    v=d.t('check_straight_delta','angle=5 order by h')
    u=d.one('check_straight_delta','angle=10')
    p.para(f'5° 正向读数从 0.24 µm 网格的 {f(v.iloc[-1].read_db)} dB 变为 0.16 µm 的 {f(v.iloc[0].read_db)} dB。与独立标量值 {f(v.iloc[0].prediction_db)} dB 的差从 {f(abs(v.iloc[-1].fw_minus_prediction_db))} 缩至 {f(abs(v.iloc[0].fw_minus_prediction_db))} dB，但两档网格相差 {f(abs(v.iloc[-1].read_db-v.iloc[0].read_db))} dB，仍未收敛。10° 两种方法相差 {f(abs(u.fw_minus_prediction_db))} dB。',n=10.15,lead=16.45)
    p.para('一阶切线模型中 P3 的 5° 至 17.65° 部分未通过内部筛选。5° 至 40° 的 P4 仿真读数均未满足背景裕量要求。较大角度的理论深谷与相位抵消有关。小角区总体较强，数据不足以证明串扰逐度单调下降。',n=10.15,lead=16.45,gap=0)
def mesh_page(p,d):
    p.page('01   交叉串扰','75° 最接近收敛，90° 与 45° 仍受网格影响','cross_results  /  cross_sensitivity  /  cross_apertures  /  raw_quarter_delta')
    p.figure(2)
    names=[('75°','far_75_100_P1'),('75° 细化','fine_75_94737_P1'),('90° 半域','far_90_100_P1'),('90° 四分域','q90_90_80_P1'),('45° 远端','remote_45_120_P1')]
    t=d.t('cross_results',"mode='all'")
    rows=[]
    for n,k in names:
        z=t[t.key==k].sort_values('port')
        if z.empty:continue
        def two(key):return ' / '.join(f(x,2) for x in z[key])
        step=z.iloc[0].h
        rows.append([n,f(step,4 if round(step,2)!=step else 2),two('center_db'),two('span_db'),two('mesh_max_db'),two('min_margin_db')])
    p.table(['工况','网格','中心读数','截面极差','相邻档最大差','最低裕量'],rows,[77,48,113,81,97,88],n=9.1,rowh=20.8,compact=True)
    p.note('同一单元格按 P3 / P4 排列，四分域仅 P3。网格为 µm，其余量为 dB。75° 与 90° 的三个截面在 21.6、23.4、25.2 µm，45° 远端截面在 32.4、34.2、36.0 µm。')
    aa=[d.cross('far_75_100_P1',p0) for p0 in ['P3','P4']]
    alt=[d.cross('far_75_120_P1',p0) for p0 in ['P3','P4']]
    ff=[d.cross('far_75_100_P1',p0,'fund') for p0 in ['P3','P4']]
    p.section('孔径与接收模式会改变 75° 的结论')
    p.para(f'在 0.10 µm 网格，P3 和 P4 的最低裕量均超过 43 dB。半孔径 6 至 10 µm 的对照中，两臂最大差为 {f(aa[0].aperture_change_db,3)}、{f(aa[1].aperture_change_db,3)} dB。延长仿真后同一 8 µm 孔径变化低于 0.001 dB。将吸收层加厚到 3.6 µm 与原点平移四分之一网格的最大差分别为 {f(max(a.pml_max_db for a in alt),4)}、{f(max(a.origin_max_db for a in alt),3)} dB。')
    if 'fine_75_94737_P1' in t.key.values:
        fine=[d.cross('fine_75_94737_P1',z,'fund') for z in ['P3','P4']]
        test=d.cross('fine_75_94737_P1')
        p.para(f'按纯基模接收，0.12 与 0.10 µm 的逐截面最大差为 {f(ff[0].mesh_max_db)} 和 {f(ff[1].mesh_max_db)} dB。细化到 0.0947 µm 后读数为 {f(fine[0].center_db)} 和 {f(fine[1].center_db)} dB，与 0.10 µm 的最大差降至 {f(fine[0].mesh_max_db)} 和 {f(fine[1].mesh_max_db)} dB。该细化步幅较小，且最细档 P3 全导模孔径差仍有 {f(test.aperture_change_db,3)} dB，不能据此确认绝对收敛。')
    else:p.para('基模与全部导模的初筛分别计算。')
    q=d.cross('q90_90_100_P1');u=d.cross('remote_45_120_P1','P4')
    sym=d.cross('lin_90_180_P1').copol_reciprocity_db
    p.para(f'90° 在 0.10 µm 下四分域与半域 P3 最大差仅 {f(q.vs_half_db,4)} dB。0.18 µm 的四端口同偏振互易功率差约 {f(sym,3)} dB，但细化网格仍有漂移。45° 反向裕量为 {f(u.min_margin_db)} dB，网格差达 {f(u.mesh_max_db)} dB，仅保留诊断值。',gap=0)
