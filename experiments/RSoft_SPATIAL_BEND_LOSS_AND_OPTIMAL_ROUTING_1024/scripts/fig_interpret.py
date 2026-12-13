"""Where the whole-route grids diverge; where the fixed-count solution changes."""
from figstyle import *
Q=NR/'supplement'
def phase118():
    result=jread(Q/'route118.json')
    tr=cread(Q/'route118_trace.csv')
    cols={k:np.array([float(r[k]) for r in tr]) for k in tr[0]}
    x=cols['s_um']*.001
    fig=head(45,'整路传播   /   数值反例','第 118 路的两档结果在最后一次升降时分开',
       '从同一支基模连续传播至端面。曲线为两档网格均有实际监视器记录的位置，扣除各自的等长直导参考。',size=(13.1,7.68))
    a=fig.add_axes([.095,.195,.339,.487]);b=fig.add_axes([.535,.195,.404,.487])
    lo,mid,hi=[result[k] for k in ('exit_lift_start_mm','midpoint_mm','exit_lift_end_mm')]
    label(a,'a    完整 150.01 mm 路线')
    label(b,'b    最后 4 mm 的基模及三导模附加损耗')
    a.axvspan(lo-result['long_straight_mm'],lo,color=PALE)
    a.axvspan(lo,hi,color='#F6E3D6')
    b.axvspan(lo,mid,color='#E8F0F7');b.axvspan(mid,hi,color='#EFF5F1')
    for z in (a,b):
        for g,col in [('M',ORANGE),('U',TEAL)]:
            y=cols[g+'_fund_db'];p=cols[g+'_guided_db']
            z.plot(x,y,c=col,lw=1.9,label=g+'   基模',zorder=4)
            z.plot(x,p,c=col,lw=1.35,ls=(0,(4,2)),label=g+'   三导模',zorder=3)
            if z==b:
                for v in [y,p]:
                    z.scatter(x[-1],v[-1],c=col,s=35,ec='white',lw=.6,zorder=5)
                    z.text(x[-1]+.086,v[-1],f'{v[-1]:.3f}',va='center',color=col,fontsize=9.5,weight='bold')
        z.set(ylabel='附加损耗  /  dB',xlabel='沿程弧长  /  mm',ylim=(-.02,.45),yticks=np.arange(0,.41,.05))
    a.set(xlim=(-2,154),xticks=[0,30,60,90,120,150])
    b.set(xlim=(145.9,150.71),xticks=[146,147,148,149,150])
    a.legend(loc='upper left',ncol=2,columnspacing=1.,fontsize=9.3)
    a.annotate('',(lo,.233),(lo-result['long_straight_mm'],.233),
               arrowprops=dict(arrowstyle='<->',color=MUTED,shrinkA=0,shrinkB=0))
    a.text(lo-result['long_straight_mm']*.5,.254,'104.74 mm 直段',ha='center',color=MUTED,fontsize=10.1)
    a.text(lo-result['long_straight_mm']*.5,.198,'功率接近，仍可能积累相位差',ha='center',color=INK,fontsize=9.3)
    for s,l,r in [('第一圆弧',lo,mid),('第二圆弧',mid,hi)]:
        b.text((l+r)*.5,.421,s,color=MUTED,va='center',ha='center',fontsize=9.6)
    facts=[dict(record='monitor',**r) for r in tr]
    facts.extend([dict(record='endpoint',**r) for r in cread(Q/'route118_prediction.csv')])
    save(fig,'45_long_route_resolution','M 和 U 的横向网格为 0.25、0.20 μm。加上 0.75005 dB 传播项后，基模总损耗分别为 1.07689、0.91558 dB。整路未收敛。',facts)
def tradeoffs():
    from opt_catalogue import tables
    by,choices=tables()
    pairs=[('O2','O1'),('P1779','O1')]
    rows=[];groups=[]
    fig=head(46,'通道代价   /   同一候选库','降低最坏通道或增加一次升降，哪些路线受益？',
       '两组都与 O1 比较。只列换路后基模预测损耗有变化的通道，向左表示减损。右侧为该路的逻辑升降次数变化。',size=(13.3,7.73))
    for k,((a,b),title,xx) in enumerate(zip(pairs,['a    O2 减 O1    /    固定 1778 次并压低峰值','b    1779 次减 O1    /    放开 1 次的最优解'],[.091,.578])):
        group=[];key='fund'
        for i,(j,h) in enumerate(zip(choices[a],choices[b]),1):
            A=by[j][key];B=by[h][key]
            if j==h:continue
            r=dict(left=a,right=b,route_id=i,left_variant=A['variant'],right_variant=B['variant'],
                   lift_change=int(A['lifts'])-int(B['lifts']),delta_db=float(A['total_db'])-float(B['total_db']),
                   left_hash=A['route_hash'],right_hash=B['route_hash'])
            for field in ['length_mm','total_db','propagation_db','planar_bend_db','vertical_transition_db','skew_turn_db','long_ramp_db','through_ramp_db']:
                r[field+'_left']=A[field];r[field+'_right']=B[field]
            rows.append(r)
            if abs(r['delta_db'])>=1.e-9:group.append(r)
        y=np.arange(len(group))
        ax=fig.add_axes([xx,.203,.312,.493]);label(ax,title)
        ax.set(xlim=(-.163,.163),xticks=[-.15,-.1,-.05,0,.05,.1,.15],yticks=y,yticklabels=[str(z['route_id']) for z in group],
            ylim=(len(group)-.42,-.64),xlabel='单路损耗变化  /  dB',ylabel='通道号')
        ax.axvline(0,lw=.9,color=INK);ax.yaxis.grid(False);ax.tick_params(axis='y',length=0,pad=8)
        ax.text(1.138,1.052,'升降',transform=ax.transAxes,ha='right',color=MUTED,fontsize=10.)
        for j,r in enumerate(group):
            v=r['delta_db'];color=TEAL if v<0 else ORANGE
            ax.barh(j,v,height=.42,color=color)
            ax.scatter(v,j,c=color,s=31,lw=.55,ec='white',zorder=3)
            long=abs(v)>.10
            s=np.sign(v)*(-1 if long else 1)
            ax.text(v+s*.008,j,f'{v:+.4f}',va='center',ha='left' if s>0 else 'right',color='white' if long else color,fontsize=9.55,weight='bold')
            count=r['lift_change'];ax.text(1.12,j,f'{count:+d}' if count else '0',ha='right',va='center',
                 color=DEEP if count else MUTED,weight='bold' if count else 'normal',transform=ax.get_yaxis_transform())
        groups.append(group)
    assert list(map(len,groups))==[7,10] and len(rows)==22
    save(fig,'46_route_tradeoffs','左图另有 5 条换路后名义成本不变的通道。右图在第 593 路多用 1 次升降，整板均值下降 0.000249 dB。所有差值均为模型值。',rows)
if __name__=='__main__':
    phase118();tradeoffs()
