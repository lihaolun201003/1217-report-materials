"""Observed structures, like-for-like comparisons and signed contributions."""
from brief_chapters import *
TAB='14_tables'
def installed(c):
    blocks=table(TAB+'/real_devices.csv')
    rv=[r for r in blocks if r['board']=='Z1778' and r['scope']=='fund']
    rv.sort(key=lambda a:int(a['route_id']))
    guided={r['route_id']:r for r in blocks if r['board']=='Z1778' and r['scope']=='guided'}
    assert len(rv)==len(guided)==17
    sg=idx(TAB+'/real_groups.csv','board','subset','scope','tier')
    def val(sub,sc):return float(sg['Z1778',sub,sc,'observed']['mean_db'])
    c.title('真实试件','1778 次方案中 17 个空间组合件的损耗',
             '按冻结时各件最细的原生网格列值。附加损耗不含材料传播项，最后一列为基模的局部数值压力区间。')
    c.stripe(f'真正边转边升降的 11 件，平均基模与三导模附加损耗为 {n(val("simultaneous","fund"),5)} 和 {n(val("simultaneous","guided"),5)} dB。计入其余 6 件直行长坡后，17 件的两项均值为 {n(val("combined","fund"),5)} 和 {n(val("combined","guided"),5)} dB。')
    rows=[['路线','形状','高度 / μm','转角','档位','基模 / dB','三导模 / dB','基模区间 / dB']]
    for r in rv:
        i=r['route_id'];g=guided[i]
        kind='斜双弧' if r['kind']=='skew_turn' else '穿弯' if r['simultaneous']=='True' else '直行'
        assert g['finest']==r['finest']
        if not c.draft:assert r['finest'] in ('U','X','Z')
        rows.append([i,kind,delta(r['height_um'],0),n(r['xy_angle_deg'],2)+'°',r['finest'],n(r['observed_db'],5),
                     n(g['observed_db'],5),n(r['pressure_lo_db'],4)+' 至 '+n(r['pressure_hi_db'],4)])
    assert sum(r[1]=='直行' for r in rows)==6
    j=max(range(17),key=lambda k:float(rv[k]['observed_db']))
    k=next(h for h,r in enumerate(rv) if r['route_id']=='741')
    r=rv[k]
    c.table([43,52,65,55,42,67,76,110],rows,pt=9.,height=20,after=10,emph=[k+1,j+1],left=(0,1))
    c.paragraph(f'第 741 路在转向 {n(r["xy_angle_deg"],2)}° 的过程中连续下降 150 μm。该件实际长 {n(r["length_mm"],3)} mm，另计传播 {n(r["propagation_db"],5)} dB，合计局部基模损耗 {n(r["total_local_db"],5)} dB。',after=7)
    c.paragraph(f'局部附加损耗最大的试件在第 {rv[j]["route_id"]} 路。17 件合计除以全板 1024 路，对每路均值的附加贡献为 {n(sum(float(t["observed_db"]) for t in rv)/1024,6)} dB。该排序没有纳入各路其他弯道和直段。',after=5)
    c.note('高度差为正表示升高。转角取水平投影绝对值之和。6 件直行长坡按原文件 through_ramp 类型计价。')
    c.sources([('试件记录',TAB+'/real_devices.csv'),('分组汇总',TAB+'/real_groups.csv'),('图 02 连续下降',2),('几何原件',GEO+'/centerlines.json')])
def pairs(c):
    p=idx(TAB+'/local_pair_summary.csv','scope','family','grid')
    r=[t for t in table(TAB+'/local_pairs.csv') if t['scope']=='fund' and t['grid']=='observed']
    r.sort(key=lambda a:int(a['route_id']))
    assert len(r)==11
    x=p['fund','all','observed'];g=p['guided','all','observed']
    higher=[t['route_id'] for t in r if float(t['delta_db'])>0]
    c.title('同端点对照','11 处弯中升降能否降低附加损耗',
            '取 Z2188 与 Z2177 的真实配对。位置、切向和净高度相同。各行以两件共同完成的最细档比较。')
    c.stripe(f'平均基模附加损耗由 {n(x["mean_D_db"],5)} 降至 {n(x["mean_new_db"],5)} dB，{x["lower_count"]} 处改善。三导模合计由 {n(g["mean_D_db"],5)} 降至 {n(g["mean_new_db"],5)} dB，{g["lower_count"]} 处改善。第 {"、".join(higher)} 路的基模损耗增加。')
    rows=[['路线','新形状','档位','原 D','新件','基模差','三导模差','转换差','基模差区间']]
    for a in r:
        rows.append([a['route_id'],a['family'],a['compared_tier'],n(a['traditional_db'],4),n(a['spatial_db'],4),
             delta(a['delta_db'],4),delta(a['guided_change_db'],4),delta(a['conversion_change_db'],4),
             delta(a['lowest_db'],3)+' 至 '+delta(a['highest_db'],3)])
    c.table([38,44,37,53,53,60,61,58,103],rows,pt=8.95,height=22,after=8,
           emph=[i for i,z in enumerate(rows) if z[0] in ['637','873','897']],
           notes='单位均为 dB。D 为两次普通升降之间穿插平转。E 为倾斜双圆弧，F 为穿弯长坡。正号表示新件损耗增加。基模差等于三导模差加转换差。区间考虑局部数值压力。')
    d={k['route_id']:k for k in r}
    a=d['637'];b=d['873']
    assert float(a['guided_change_db'])<0 and float(b['guided_change_db'])<0<float(b['delta_db'])
    c.section('第 637 路和第 873 路为什么不同')
    c.paragraph(f'第 637 路的三导模损耗下降 {n(-float(a["guided_change_db"]),4)} dB，足以抵消转换差。第 873 路也保住了更多导模功率，但转换差增加 {n(b["conversion_change_db"],4)} dB，基模接收时反而多损失 {n(b["delta_db"],4)} dB。',after=7)
    c.section('局部平均改善不能直接用于整板')
    q=float(x['sum_total_delta_over_1024_db'])
    c.paragraph(f'若只计上述 11 件及实际长度差，把合计差值摊到 1024 路，得到 {delta(q,6)} dB。该量把传统 D 也视为连续整体。整板逐件预算要另看 D 被拆成 C、B、C 的误差，以及整路光场进入这段结构之前的状态。',after=3)
    c.section('把传统件拆成三段会怎样')
    c.paragraph('连续 D 减去分段预算，基模低 0.00098 至 0.01229 dB，三导模高 0.00836 至 0.05713 dB。将 11 处全部改用连续 D，Z2188 的平均基模预算从 0.838688 变为 0.838647 dB，仍高于 Z2177 的 0.837949 dB。逐件的优劣方向也都未改变。',after=3)
    c.sources([('连续与分段',MECH+'/D_vs_block_sum.csv'),('端点配对',GEO+'/matched_endpoints.csv'),('逐档损耗',TAB+'/local_pairs.csv'),('配对汇总',TAB+'/local_pair_summary.csv'),('图 03 原位对照',3)])
if __name__=='__main__':
    c=Book('real_check',True);installed(c);pairs(c);c.save()
