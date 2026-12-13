"""Separate count and height distribution for the ordinary, complete R=15 mm S bends."""
from figstyle import *
from recipes import read_recipes
from collections import Counter
def analysis():
    nat=cread(NR/'vertical_laboratory.csv')
    value={int(a['height_um']):a for a in nat}
    assert len(nat)==len(value)==10
    h=sorted(value)
    counts={tag:Counter() for tag in ORD};n=Counter()
    for r in read_recipes(set(ORD)):
        counts[r['board']].update(int(k[1:]) for k in r['vertical_ids']);n[r['board']]+=1
    assert len(n)==12 and set(n.values())=={1024}
    rows=[];effects=[]
    for sc in ['fund','guided']:
        C={};N={};p={};v=np.array([float(value[j][sc+'_db']) for j in h])
        for tag in ORD:
            c=counts[tag];N[tag]=sum(c.values())
            assert set(c)<=set(h)
            num=np.array([c[j] for j in h]);p[tag]=num/N[tag]
            C[tag]=v@p[tag]
            for j in range(len(h)):
                rows.append(dict(board=tag,scope=sc,height_um=h[j],count=int(num[j]),fraction=p[tag][j],
                     component_db=v[j],per_channel_db=v[j]*num[j]/1024,monitor_sha=value[h[j]]['mon_sha256']))
        for t in ORD:
            b='Z1778'
            count=(N[t]-N[b])*(C[t]+C[b])/(2*1024)
            mix=(C[t]-C[b])*(N[t]+N[b])/(2*1024)
            result=N[t]*C[t]/1024;ref=N[b]*C[b]/1024
            assert abs(count+mix-result+ref)<1e-12
            effects.append(dict(board=t,scope=sc,ordinary_count=N[t],mean_per_transition_db=C[t],
                ordinary_per_channel_db=result,target=b,reference_per_channel_db=ref,
                count_effect_db=count,height_mix_effect_db=mix,net_excess_vs_Z1778_db=result-ref))
    direct=ROOT/'14_tables'
    cwrite(direct/'vertical_frequencies.csv',rows);cwrite(direct/'vertical_count_mix.csv',effects)
    return h,value,rows,effects

def render():
    h,v,rows,effects=analysis()
    d={e['board']:e for e in effects if e['scope']=='fund'}
    z=d['Z8204'];b=d['Z1778']
    print('ordinary count decomposition',z,b)
    fig=head(33,'普通双圆弧   /   R = 15 mm','普通升降减少了，剩余升降的平均单次损耗有所增加',
       f"8204 到 1778 方案，普通双圆弧从 {z['ordinary_count']} 次减至 {b['ordinary_count']} 次。高度分布改变，单次基模附加损耗从 {z['mean_per_transition_db']:.4f} 增至 {b['mean_per_transition_db']:.4f} dB。",size=(13.,7.65))
    ax=fig.add_axes([.091,.232,.397,.435]);bx=fig.add_axes([.59,.232,.332,.435])
    label(ax,'A    逐高度原生结果',y=1.156)
    label(bx,'B    每通道普通升降的基模附加损耗',y=1.156,x=-.116)
    ax.text(0,1.064,'方芯 7 μm　·　笛卡尔 BeamPROP，按直导去嵌',transform=ax.transAxes,color=SUB,fontsize=9.5)
    bx.text(-.116,1.064,'按各方案的实际高度频数加权，除以 1024',transform=bx.transAxes,color=SUB,fontsize=9.5)
    for sc,color,marker,name in [('fund',BLUE,'o','基模'),('guided',TEAL,'s','三导模合计')]:
        y=[float(v[j][sc+'_db']) for j in h]
        ax.plot(h[:-1],y[:-1],color=color,lw=1.5)
        ax.scatter(h,y,s=52,c=color,marker=marker,zorder=4,edgecolor='white',linewidth=.95,label=name)
        if sc=='fund':
            for j in [200,250]:
                idx=h.index(j);vv=y[idx]
                halo(ax.text(j,vv+(.007 if j==200 else -.016),f'{vv:.4f}',ha='center',color=DEEP,fontsize=9.7,weight='bold'))
    ax.set(ylim=(0,.167),xlim=(17,740),ylabel='附加损耗 / dB',xlabel='净升降高度的绝对值 / μm',xticks=[50,150,250,350,450,700],yticks=np.arange(0,.161,.04))
    ax.grid(axis='x',visible=False)
    ax.axvspan(465,685,color=PALE,zorder=-5)
    ax.legend(loc='upper right',bbox_to_anchor=(1.01,1.005),fontsize=9.8)
    ax.text(574,.015,'未采样',ha='center',va='center',color=SUB,fontsize=9)
    tags=['Z8204','Z2993','Z2188','Z2177','variable_radius','Z2015','Z1778']
    x=np.array([d[t]['ordinary_per_channel_db'] for t in tags]);yy=np.arange(len(tags))
    bx.grid(axis='y',visible=False)
    bx.barh(yy,x,height=.54,color=[TEAL if t=='Z1778' else BLUE if t=='Z8204' else '#89A8BF' for t in tags])
    for t,y,c in zip(tags,yy,x):
        bx.text(c+.011,y,f'{c:.4f}',fontsize=10.4,ha='left',va='center',color=TEAL if t=='Z1778' else INK,weight='bold' if t in ['Z8204','Z1778'] else 'regular')
    bx.set(yticks=yy,yticklabels=[lab(t) for t in tags],xlim=(0,.605),ylim=(len(tags)-.4,-.62),xticks=np.arange(0,.61,.1),xlabel='普通双圆弧贡献 / dB')
    count,mix,diff=(z[k] for k in ['count_effect_db','height_mix_effect_db','net_excess_vs_Z1778_db'])
    fig.text(.51,.119,f'基模均值变化　　次数减少 −{count:.4f} dB　　高度构成改变 +{abs(mix):.4f} dB　　合计 −{diff:.4f} dB',ha='center',color=INK,weight='bold',fontsize=11.1)
    save(fig,'33_vertical_cost','仅统计普通双圆弧，未计传播、平面弯、组合件与交叉。次数和高度构成的贡献用两种替换顺序的平均值分摊。左图连线仅辅助读图。',rows)
if __name__=='__main__':render()

