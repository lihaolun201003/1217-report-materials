"""The mean versus peak frontier at each feasible lift cap; 22 shared profiles."""
from figstyle import *
D=MILP/'three_objectives'
def plot():
    p=cread(D/'pareto.csv')
    assert len(p)==53 and all(v['gap']=='0' and v['geometry_pass']=='True' for v in p)
    z=[r for r in cread(D/'profiles.csv') if r['left']=='Q1779' and r['right']=='O2']
    assert len(z)==22 and all(float(r['delta_mean_db'])<0 and float(r['delta_peak_db'])==0 for r in z)
    peaks=sorted({int(v['peak_ndb']) for v in p})
    f=head(48,'多目标优化   /   次数、均值与峰值','保住最低峰值的同时，多一次升降仍能降低平均损耗',
         '38 个升降上限与 3 个峰值上限给出 53 个不同的非支配目标组合。右侧比较峰值最低的两份方案。',size=(13.6,7.5))
    ticks=[1778,1784,1790,1796,1802,1808,1815]
    a=f.add_axes([.111,.530,.435,.18])
    label(a,'A    各升降次数下的非支配方案',y=1.12)
    a.set(ylim=(-.42,2.5),yticks=range(3),yticklabels=[f'{t/1.e9:.6f}' for t in peaks],
          xticks=ticks,xlim=(1776.7,1816.4),ylabel='峰值  /  dB')
    a.tick_params(labelbottom=False)
    rows=[]
    for j,(k,c) in enumerate(zip(peaks,[TEAL,BLUE,ORANGE])):
        x=[int(t['lifts']) for t in p if int(t['peak_ndb'])==k]
        a.scatter(x,np.full(len(x),j),color=c,s=29,edgecolor='white',lw=.65,zorder=3)
        if j>0:halo(a.text(1784.4 if j==2 else 1803.8,j,str(len(x))+' 个',va='center',fontsize=10.,color=c,weight='bold'))
        else:halo(a.text(1809,.48,'全程可达',ha='center',va='center',fontsize=10.,color=c,weight='bold'))
    b=f.add_axes([.111,.178,.435,.218])
    label(b,'B    保持最低峰值需要付出的均值代价',y=1.074)
    b.set(xticks=ticks,xlim=a.get_xlim(),ylim=(-3.5,74),yticks=[0,20,40,60],ylabel='均值增加  /  μdB',xlabel='整板升降次数')
    for i in range(1778,1816):
        opts=[v for v in p if int(v['lifts'])==i]
        best=min(int(v['mean_lower_sum_ndb']) for v in opts)
        for v in opts:
            u=(int(v['mean_lower_sum_ndb'])-best)/(1024*1000)
            rows.append(dict(section='efficient',cap=i,solution=v['board'],mean_db=v['mean_db'],max_db=v['max_db'],premium_microdb=u))
            if int(v['peak_ndb'])==peaks[0]:
                if u>0:b.bar(i,u,width=.69,color=TEAL,zorder=3)
                else:b.plot(i,0,'o',c=BLUE,ms=3.1)
    b.text(1780,65,'60.48',va='center',ha='center',color=TEAL,weight='bold')
    b.text(1798,14,'1.03 至 5.73',va='center',ha='center',color=TEAL,weight='bold')
    b.text(1809,29,'23 个上限\n不增加均值',ha='center',va='center',color=BLUE,weight='bold',linespacing=1.5)
    c=f.add_axes([.69,.178,.257,.53])
    label(c,'C    从 O2 换成 Q1779 的均值改善',x=-.36,y=1.045)
    c.set(xlim=(0,465),xlabel='平均损耗降低  /  μdB',xticks=[0,100,200,300,400])
    legend=['v3.0','前向 28','近轴 28','前向 24','近轴 24','相位 M','相位 F','相位 U']
    order=[0,1,3,2,4,5,6,7]+list(range(8,22))
    tick=[]
    for k,j in enumerate(order):
        w=z[j];value=-1.e6*float(w['delta_mean_db'])
        col=ORANGE if j==0 else BLUE if j<8 else TEAL
        if j<8:title=legend[j]
        else:
            title=('24 · ' if j<15 else '28 · ')+['芯宽 −','芯宽 +','折差 −','折差 +','波长 −','波长 +','缩小'][(j-8)%7]
        tick.append(title)
        c.hlines(k,0,value,color=col,lw=1.4,alpha=.57)
        c.scatter(value,k,c=col,s=24,zorder=4)
        rows.append(dict(section='profile',solution='Q1779',reference='O2',scenario=w['scenario'],gain_microdb=value,
                         delta_peak_db=w['delta_peak_db']))
    for y in [.5,7.5,14.5]:c.axhline(y,c=LITE,lw=.85)
    c.set(yticks=np.arange(len(tick)),yticklabels=tick,ylim=(len(tick)-.4,-.65))
    c.tick_params(axis='y',labelsize=8.4);c.yaxis.grid(False)
    halo(c.text(267,0,'249.33',va='center',color=ORANGE,weight='bold'))
    save(f,'48_three_objectives','1 μdB 为百万分之一 dB，用来区分离散成本。22 个计算情景中两方案峰值各自相同。Q1779 是保留 O2 峰值并将次数放宽至 1779 的均值最优解。',rows)
if __name__=='__main__':plot()
