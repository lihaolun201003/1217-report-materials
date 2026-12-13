"""Common drift sweeps and guard rails. Recompute two trajectories from complex fields."""
from figstyle import *
P=ME/'phase_pressure'
def readf(path):
    with gzip.open(path,'rt',encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f)
def plot():
    trace=[];runs={}
    for family in ['h28w','s28w']:
        name=family+'_history'
        curves=[r for r in readf(P/(name+'_sweep.csv.gz')) if r['board']=='Z1778' and r['scope']=='fund']
        routes=[r for r in readf(P/(name+'_per_route.csv.gz')) if r['board']=='Z1778' and r['scope']=='fund']
        assert len(routes)==1024 and len(curves)==1201
        trace.extend(dict(kind='board',**r) for r in curves)
        runs[family]=curves,routes
    a,p=runs['h28w']
    x=np.array([float(r['rate_deg_per_cm']) for r in a])
    assert all(r['worst_id']=='610' for r in a)
    matches={r['seq_key']:int(r['route_id']) for r in p if r['route_id'] in ['610','117','741']}
    modes={}
    with gzip.open(P/'h28w_history.jsonl.gz','rt',encoding='utf-8') as f:
        for line in f:
            row=json.loads(line)
            if row['seq_key'] not in matches:continue
            rid=matches[row['seq_key']]
            E=np.array(row['real'][0])+1j*np.array(row['imag'][0])
            v=np.ones((1,len(x)),complex)
            for d in row['lengths_um']:v=np.vstack([v,v*np.exp(1j*np.radians(x)*d/10000.)])
            raw=p[rid-1];assert int(raw['route_id'])==rid
            y=-10*np.log10(abs(E@v)**2/float(row['ref'][0]))+float(raw['length_mm'])*.005
            assert max(abs(u-float(raw[k])) for u,k in [(y.min(),'d30_min_db'),(y.max(),'d30_max_db'),(y[600],'nominal_db')])<1.e-9
            modes[rid]=y-y[600]
            trace.extend(dict(kind='route',route_id=rid,level='h28w',scope='fund',board='Z1778',rate_deg_per_cm=z,total_db=t,
                change_db=t-y[600]) for z,t in zip(x,y))
    fig=head(42,'整路相干传播  /  相位压力','长直段内的相位漂移对单路和整板均值的影响相差很大',
        'Z1778 保持几何不变。对内部至少 6 mm 的直段，在末端同时改变两支奇模相位。全板各路采用同一漂移率。')
    left=fig.add_axes([.105,.505,.425,.194]);bottom=fig.add_axes([.105,.178,.425,.186],sharex=left)
    rank=fig.add_axes([.635,.183,.31,.514])
    label(left,'A   单路基模损耗变化  /  dB',y=1.215)
    label(bottom,'B   整板平均变化  /  10⁻³ dB',y=1.13)
    label(rank,'C   各路在扫描区间内的损耗极差',y=1.085)
    for ax in [left,bottom]:
        ax.axvspan(-3,3,color='#E0F1F0',zorder=-2)
        ax.axhline(0,color='#8B9DA8',lw=.9)
        ax.set_xlim(-30.,30.)
        ax.set_xticks(np.arange(-30,31,10))
    for rid,col in [(117,ORANGE),(610,BLUE),(741,TEAL)]:
        left.plot(x,modes[rid],color=col,lw=1.45,label=str(rid)+' 路')
    left.legend(ncol=3,bbox_to_anchor=(1.031,1.072),loc='lower right',borderaxespad=.1,
          handlelength=1.12,fontsize=8.8,columnspacing=.8,handletextpad=.45)
    left.tick_params(axis='x',labelbottom=False);left.set_ylabel('ΔL')
    left.set_ylim(-.162,.162);left.set_yticks([-.15,-.075,0,.075,.15])
    for f,name,color,ls in [('h28w','前向根',TEAL,'-'),('s28w','近轴',PURPLE,'--')]:
        r,v=runs[f]
        y=np.array([float(t['mean_db']) for t in r])
        bottom.plot(x,(y-y[600])*1000,color=color,lw=1.7,ls=ls,label=name)
        bins=sorted(v,key=lambda z:-float(z['d30_width_db']))
        spans=np.array([float(r['d30_width_db']) for r in bins])
        trace.extend(dict(kind='rank',rank=j+1,**row) for j,row in enumerate(bins))
        rank.plot(np.arange(1,len(spans)+1),spans,lw=1.8,ls=ls,color=color,label=name)
        if f=='h28w':
            count=int(sum(spans>.05));assert count==555
            assert bins[0]['route_id']=='117'
            rank.scatter([1,count],[spans[0],spans[count-1]],s=26,facecolor=TEAL,edgecolor='white',lw=.8,zorder=4)
            rank.axhline(.05,c='#7792A8',lw=.9,ls=':')
            rank.plot([count,count],[0,.05],color='#7792A8',ls=':',lw=.9)
            rank.annotate('第 117 路   %.4f dB'%spans[0],(1,spans[0]),(140,spans[0]+.003),color=TEAL,
                arrowprops=dict(arrowstyle='-',color=TEAL,lw=.8),fontsize=9.6,va='center')
    bottom.set_xlabel('单位直段长度的奇模相位漂移  /  (°/cm)')
    rank.set_ylabel('基模损耗极差  /  dB');rank.set_xlabel('按各自极差从大到小排列')
    rank.set_xlim(-20,1032);rank.set_xticks([1,256,512,768,1024]);rank.set_ylim(0,.32)
    rank.legend(loc='upper right',bbox_to_anchor=(1,.91))
    rank.text(.57,.452,'前向根模型',transform=rank.transAxes,fontsize=9.5,color=SUB)
    rank.text(.57,.386,'555 路',transform=rank.transAxes,fontsize=14,weight='bold',color=TEAL)
    rank.text(.57,.324,'极差超过 0.05 dB',transform=rank.transAxes,fontsize=9.5,color=INK)
    rank.annotate('',xy=(count,.05),xytext=(count+67,.093),arrowprops=dict(arrowstyle='-',color=TEAL,lw=1.))
    save(fig,'42_phase_pressure','A 采用前向根模型。A、B 均相对于零漂移，纵轴量级不同。浅色区标出 ±3°/cm。扫描幅度为数值压力假设，不表示工艺分布。',trace)
if __name__=='__main__':plot()
