"""Fig. 35. Two distinct questions: what projects onto the new transverse
basis at the entrance, and how much power emerges from the entire device."""
from figstyle import *
import figstyle as fs
B=ME/'bend_planes'
D=B/'orientation'
def plot(layout=False):
    data=[r for r in cread(B/'rotated_measurements.csv') if r['grid']=='M']
    assert len(data)==113
    routes={593:ORANGE,741:TEAL,637:BLUE}
    curves=[r for r in cread(D/'independent.csv') if r['level']=='h28w' and int(r['route_id']) in routes and r['code']!='aligned']
    tests=[] # No registered rotated-arc pair in the released BeamPROP subset.
    src=[]
    fig=head(35,'弯曲面与模式转换','同样的弧长和曲率，改变弯曲方向仍会改变出口功率',
        '左图投影真实结构中已经存在的奇模场。右图仅转动某一段弧的曲率向量，连续传播至出口，端点随之改变。')
    ax=fig.add_axes([.102,.207,.315,.456])
    bx=fig.add_axes([.532,.207,.41,.456])
    label(ax,'A   进入下一弧时，奇模场指向哪里？',x=-.17,y=1.105)
    label(bx,'B   同一部件仅改变一段弧的弯曲方向',x=-.124,y=1.105)
    z=np.linspace(0,90,181)
    ax.plot(z,100*np.sin(np.deg2rad(z))**2,color=MUTED,ls=(0,(2.5,2.5)),lw=1.5)
    for k,color,marker in [('E',BLUE,'o'),('F',TEAL,'^')]:
        g=[r for r in data if r['family']==k]
        assert len(g)=={'E':29,'F':84}[k]
        x=np.array([float(r['plane_gap_deg']) for r in g]);y=np.array([float(r['entry_transverse_share'])*100 for r in g])
        ax.scatter(x,y,s=26 if k=='E' else 52,c=color,edgecolors='white',alpha=.9,lw=.65,zorder=3,marker=marker)
        for q,u,v in zip(g,x,y):
            src.append(dict(panel='A',id=q['id'],series=k,angle_deg=u,entry_share_percent=v,entry_odd_percent=float(q['entry_odd'])*100))
    ax.set(xlim=(-3,94),xticks=[0,15,30,45,60,75,90],ylim=(-4,105),yticks=[0,25,50,75,100],
          xlabel='前后两个弯曲面的夹角 α / °',ylabel='垂直新弯曲面的功率占奇模功率之比 / %')
    ax.text(.03,.89,'▲  F   84 个部件',transform=ax.transAxes,weight='bold',color=TEAL)
    ax.text(.03,.792,'●  E   29 个部件',transform=ax.transAxes,weight='bold',color=BLUE)
    ax.text(.52,.104,'虚线为 sin² α',transform=ax.transAxes,color=MUTED)
    ax.annotate('84 点近乎重合',xy=(89.99,99.99),xytext=(32,96.5),va='center',fontsize=9.3,color=TEAL,
         arrowprops=dict(arrowstyle='->',color=TEAL,shrinkB=6,connectionstyle='arc3,rad=-.10',lw=1))
    bx.axvline(0,color=MUTED,lw=1,ls='--')
    for i,c in routes.items():
        g=sorted((r for r in curves if int(r['route_id'])==i),key=lambda r:float(r['applied_deg']))
        assert len(g)==24
        x=[float(r['applied_deg']) for r in g];y=[float(r['fund_db']) for r in g]
        bx.plot(x+[180],y+y[:1],color=c,lw=2,marker='.',ms=3.6,label=str(i))
        bx.text(189,y[0]+{637:-.008,741:.008,593:0}[i],str(i),color=c,weight='bold',ha='left',va='center',fontsize=10.2)
        for r in g:
            src.append(dict(panel='B',id=r['id'],route_id=i,board=r['board'],series=r['level'],angle_deg=r['applied_deg'],
                         excess_db=r['fund_db'],shift_um=r['exit_departure_um']))
        points=[r for r in tests if int(r['route_id'])==i]
        if points:
            px=[float(r['applied_deg']) for r in points];py=[float(r['rotated_fund_db']) for r in points]
            bx.scatter(px,py,color='white',edgecolors=c,s=45,lw=1.8,zorder=5)
            for r,a,v in zip(points,px,py):
                src.append(dict(panel='B',id=r['id'],route_id=i,board=r['board'],series='BP_M',angle_deg=a,excess_db=v,
                         shift_um=r['exit_departure_um'],sha256=r['monitor_sha']))
    bx.set(xlim=(-182,223),xticks=[-180,-90,0,90,180],ylim=(0,.405),yticks=np.arange(5)/10,
           xlabel='相对实际弯曲方向的转角 / °',ylabel='完整部件基模附加损耗 / dB')
    bx.text(.58,.90,'虚线处为原始方向',color=MUTED,fontsize=9.5,transform=bx.transAxes)
    save(fig,'35_bend_planes','左图采用 BeamPROP M 级。右图每 15° 使用一次 h28w 独立传播结果，未做旋转构形的原生复核。旋转对照用于解释机制，不能直接用于改路。',src)
if __name__=='__main__':
    layout='--layout' in sys.argv
    if layout:fs.FIG=S/'provisional_figures'
    plot(layout)

