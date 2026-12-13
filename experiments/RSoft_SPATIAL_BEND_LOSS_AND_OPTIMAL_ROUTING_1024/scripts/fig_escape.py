"""Port-power accounting after carrying the measured field into a straight."""
import figstyle as fs
from figstyle import *
E=ME/'escape'
NAMES=[('V50','垂直 50 μm'),('D637','637 · 传统'),('Z2177_637','637 · 倾斜'),('Z1778_741','741 · 穿弯'),('Z1778_235','235'),('Z1778_117','117'),('Z2177_139','139')]
def values(v):
    with np.load(E/f"{v['name']}_{v['grid']}_{v['mode']}.npz") as z:
        scale=float(z['scale']);m=z['monitor'];f=z['straight'];prior=z['parent']
    a=m[:,1:5]*scale;b=f[:,1:5]
    assert abs(a[0,1]-prior[2])<1.e-7 and abs(m[-1,0]-6000)<1.e-7
    def group(w):return w[:,0]+w[:,2]+w[:,3]
    g=group(a);ref=group(b)
    z=m[:,0]/1000.
    window=-10*np.log10(a[:,1]/b[:,1]);guided=-10*np.log10(g/ref)
    delta=window-window[0];other=guided-guided[0]
    assert abs(other[-1]-float(v['guided_change_db']))<1.e-9
    assert abs(delta[-1]-float(v['window_change_db']))<1.e-9
    return [dict(s_mm=t,case=v['name'],grid=v['grid'],method=v['mode'],
            unguided_residual_per_mille=1000*(a[i,1]-g[i]),oddXY_per_mille=1000*(g[i]-a[i,0]),
            observed_escape_per_mille=1000*(a[0,1]-a[i,1]),guided_net_per_mille=1000*(g[0]-g[i]),
            window_increment_db=delta[i],guided_increment_db=other[i]) for i,t in enumerate(z) if i%10==0 or i==len(z)-1]
def plot(preview=False):
    if preview:fs.FIG=S/'provisional_figures'
    trials=cread(E/'trials.csv')
    data=[];bank={};keys=[]
    for v in trials:
        table=values(v);data+=table
        key=v['name'],v['grid'],v['mode'];bank[key]=table
    if not preview:assert len(bank)==15
    first=bank['Z1778_741','F','handoff']
    tips=first[-1]
    desc='在原出口后增加 6 mm 无弯曲波导，保留完整复场。第 741 路窗口损耗增加 %.4f dB，三导模损耗变化 %+.5f dB。'%(tips['window_increment_db'],tips['guided_increment_db'])
    fig=head(41,'功率平衡   /   远端接收','窗口里的剩余功率有多少会继续留在波导中？',desc.replace('-','−'))
    ax=fig.add_axes([.101,.226,.382,.438])
    label(ax,'A   第 741 路的三导模以外功率',y=1.12)
    for key,title,c in [('unguided_residual_per_mille','窗口内剩余',BLUE),('observed_escape_per_mille','窗口净流出',ORANGE),('guided_net_per_mille','三导模净减少',TEAL)]:
        ax.plot([x['s_mm'] for x in first],[x[key] for x in first],c=c,lw=2,label=title)
    ax.set_xlim(0,6);ax.margins(y=.13);ax.set(xlabel='附加直段长度  (mm)',ylabel='占入射功率的比例  (‰)')
    ax.legend(loc='center right',bbox_to_anchor=(.99,.55))
    ax.text(.98,.184,'末端剩余   %.4f ‰'%tips['unguided_residual_per_mille'],transform=ax.transAxes,
            color=DEEP,ha='right',va='bottom',fontsize=10.2,weight='bold')
    ax=fig.add_axes([.631,.226,.301,.438])
    label(ax,'B   窗口内剩余功率的变化',x=-.16,y=1.12)
    y=np.arange(len(NAMES))[::-1]
    for j,(name,tag) in enumerate(NAMES):
        q=bank.get((name,'F','handoff'))
        if not q:continue
        a,b=[x['unguided_residual_per_mille']for x in (q[0],q[-1])]
        ax.plot([a,b],[y[j]]*2,lw=2,c=LITE)
        ax.scatter(a,y[j],s=60,c=BLUE,ec='white',zorder=3)
        ax.scatter(b,y[j],s=48,c=TEAL,ec='white',marker='D',zorder=3)
        ax.text(max(a,b)+.18,y[j],f'{a:.2f}',va='center',color=DEEP,fontsize=9.5)
    ax.set_yticks(y,[s for n,s in NAMES]);ax.set_ylim(-.54,6.54)
    ax.set_xlabel('占入射功率的比例  (‰)');ax.yaxis.grid(False)
    amax=max(x[0]['unguided_residual_per_mille']for (key,t,m),x in bank.items()if t=='F' and m=='handoff')
    ax.set_xlim(-.057*amax,1.184*amax)
    ax.legend(handles=[Line2D([],[],marker=op,ls='none',ms=6,c=c,label=lab)for op,c,lab in [('o',BLUE,'原出口（标值）'),('D',TEAL,'延长 6 mm')]],
          loc='lower left',bbox_to_anchor=(-.04,1.002),ncol=2,borderaxespad=0)
    save(fig,'41_remote_plane','F 级标量 BeamPROP。剩余功率为窗口总功率减去三导模功率，包含未分解场和投影误差。窗口净流出受边界影响，不能直接当作实测辐射。',data)
if __name__=='__main__':plot('--layout' in sys.argv)
