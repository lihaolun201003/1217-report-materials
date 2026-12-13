"""Plot directional proximity pressure, never merged with total-port evidence."""
from figstyle import *
P=XT/'modal'/'exposure'

def counts(tags):
    table=[]
    for tag in tags:
        channels=cread(P/(tag+'_channels.csv'))
        d=np.load(P/(tag+'_integrated.npz'))
        assert len(channels)==1024 and all(float(v['fraction'])==.01 for v in channels)
        for side,k in [('upper','inbound_db'),('lower','lower_db')]:
            M=.99*d['fund_'+side]+.01*d['odd_'+side]
            assert np.array_equal(np.isfinite(M),~np.eye(1024,dtype=bool))
            y=10*np.log10(np.nansum(M,axis=0))
            assert np.max(abs(y-np.array([float(v[k]) for v in channels])))<1.e-9
            r=dict(board=tag,side=side,fraction=.01,median_db=np.median(y),p95_db=np.quantile(y,.95),
                 p99_db=np.quantile(y,.99),maximum_db=y.max(),receiver=int(y.argmax()+1))
            for v in (85,80,75,70,65,60):r[f'at_or_above_minus{v}']=int(sum(y>=-v))
            table.append(r)
        d.close()
    return table

def render():
    tags=['Z1778','Z2177']
    selected={s:cread(P/(s+'_channels.csv')) for s in tags}
    x=counts(tags)
    n1,_,n2,_=[u['at_or_above_minus70'] for u in x]
    assert n1==x[1]['at_or_above_minus70'] and n2==x[3]['at_or_above_minus70']
    save_to=tags+['O'+str(i) for i in range(8) if (P/('O'+str(i)+'_channels.csv')).exists()]
    cwrite(P/'tail_counts.csv',counts(save_to) if len(save_to)>2 else x)
    fig=head(38,'零交叉   /   近邻耦合压力','1778 方案的最大累计压力较低，达到 −70 dB 的通道却更多',
        f"假设沿程有 1% 功率处于奇模。累计压力达到 −70 dB 的接收端，1778 方案有 {n1} 个，2177 方案有 {n2} 个。积分上下端给出相同计数。",size=(13.38,7.68))
    ax=fig.add_axes([.091,.216,.408,.452]); bx=fig.add_axes([.641,.216,.239,.452])
    label(ax,'A   对每板的 1024 个接收端排序',y=1.183)
    label(bx,'B   高压力接收端的主要来源',y=1.183,x=-.271)
    raw=[]
    ax.axvline(-70,color=MUTED,ls=(0,(3,3)),lw=1)
    for tag,col,ls in zip(tags,[TEAL,ORANGE],['-','--']):
        a=sorted(selected[tag],key=lambda r:-float(r['inbound_db']))
        for j,t in enumerate(a):raw.append(dict(rank_overall=j+1,**t))
        pts=np.array([float(v['inbound_db']) for v in a])[::-1]
        k=int((pts>=-70).sum())
        xx=np.r_[-85.6,pts];yy=np.r_[len(pts),np.arange(len(pts),0,-1)]
        ax.step(xx,yy,where='pre',lw=1.95,c=col,ls=ls,label=tag[1:]+' 次升降')
        ax.plot([-70,pts[-1]],[k,1],'o',ms=6,mec='white',mew=.8,color=col,zorder=4)
        halo(ax.annotate(str(k),(-70,k),xytext=(0,8),textcoords='offset points',color=col,ha='center',fontsize=10.8,weight='bold'))
    ax.set(yscale='log',xlim=(-85.6,-60),ylim=(.82,1460),xlabel='给定累计压力 / dB',ylabel='达到该水平的接收端数')
    ax.set_yticks([1,4,10,20,50,100,300,1024],['1','4','10','20','50','100','300','1024'])
    ax.set_xticks([-85,-80,-75,-70,-65,-60]);ax.minorticks_off()
    ax.legend(bbox_to_anchor=(-.02,1.036),loc='lower left',ncol=2,borderaxespad=0)
    bx.set(xlim=(0,100),ylim=(-.58,4.98))
    bx.set_axis_off()
    for px,txt,align in [(-.311,'升降数 · 路号','left'),(0,'第一来源及其功率占比','left'),(1.285,'合计 / dB','right')]:
        bx.text(px,1.082,txt,ha=align,va='center',fontsize=9.8,color=SUB,transform=bx.transAxes)
    for j,(k,col) in enumerate(zip(tags,[TEAL,ORANGE])):
        vals=[v for v in raw if v['board']==k][:3-j]
        for i,v in enumerate(vals):
            h=4.46-i*.95-3.28*j
            s=float(v['main_share'])*100
            bx.barh(h,100,height=.65,color=GRID)
            bx.barh(h,s,height=.65,color=col)
            bx.text(-31,h,k[1:]+' · '+v['receiver'],va='center',fontsize=9.85,color=col,weight='bold')
            bx.text(4,h,f"{v['main_source']} 路    {s:.1f}%",va='center',fontsize=10,color='white',weight='bold')
            bx.text(128.5,h,f"{float(v['inbound_db']):.2f}".replace('-','−'),ha='right',va='center',fontsize=10.1,weight='bold')
    bx.plot([-.269,1.285],[.47,.47],transform=bx.transAxes,lw=.8,color=LITE,clip_on=False)
    bx.text(-.268,-.138,'灰色为其余来源，按线性功率相加',ha='left',transform=bx.transAxes,fontsize=9.7,color=SUB)
    save(fig,'38_exposure_tail','沿发射路径按局部间距积分，忽略方向失配，取区间上端。奇模比例与 −70 dB 均为比较假设。图中数值仅为工程压力，不能当作端口串扰或验收限值。',raw)
if __name__=='__main__':render()

