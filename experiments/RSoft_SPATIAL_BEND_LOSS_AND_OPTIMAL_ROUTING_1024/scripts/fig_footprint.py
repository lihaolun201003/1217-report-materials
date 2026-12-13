"""Same-pose comparison of three-arc ramps with the inclined biarc."""
from figstyle import *
import figstyle as fs
D=SCANS/'footprint'
def sample(layout):
    items=cread(D/'contrast.csv')
    # The complete comparisons available at freeze are s28w and h28w.
    keep=[r for r in items if r['scope']=='fund' and r['family']=='F3' and r['minus']=='E' and r['pair']!='offgrid']
    tab={(r['level'],r['pair']):r for r in keep}
    assert len(tab)==len(keep)
    rows=[]
    for (k,p),v in sorted(tab.items()):
        if k!='h28w':continue
        assert v['both_central']=='True'
        r={z:v[z] for z in ['pair','theta_deg','height_um','extra_mm']}
        for l in ('h28w','s28w','BP_M','BP_F'):
            if (l,p) in tab:
                for z in ['extra_db','delta_prop_db','including_prop_db']:r[l+'_'+z]=float(tab[l,p][z])
        a=r['s28w_including_prop_db'];b=r['h28w_including_prop_db']
        r.update(sign_disagreement=a*b<0,advantage=min(-a,-b),both_below_minus005=max(a,b)<-.005,both_above_005=min(a,b)>.005)
        rows.append(r)
    assert len(rows)==72
    if not layout:
        cwrite(D/'cross_method.csv',rows)
    return rows
def render(layout):
    if layout:fs.FIG=S/'provisional_figures'/'footprint'
    t=sample(layout)
    h=sum(u['both_below_minus005'] for u in t)
    above=sum(u['both_above_005'] for u in t)
    small=sum(u['sign_disagreement'] for u in t)
    assert max(float(u['theta_deg']) for u in t if u['both_below_minus005'])<=15
    fig=head(37,'等端点对照   /   两侧预留长度','小转角处，三弧长坡能否降低损耗取决于两侧可用长度',
        f"将三弧长坡 F3 与倾斜双圆弧 E 放在相同起止位姿。以 0.005 dB 为比较门槛，两种谱元模型一致支持 F3 的有 {h}/72 组，支持 E 的有 {above}/72 组。",size=(13.47,7.7))
    ax=fig.add_axes([.140,.203,.397,.456]);bx=fig.add_axes([.664,.237,.272,.394])
    label(ax,'A   F3 减 E 的基模损耗，含传播（千分之一 dB）',x=-.234,y=1.169)
    label(bx,'B   固定转角 5°、升高 300 μm',x=-.193,y=1.265)
    a=sorted({float(r['theta_deg']) for r in t})
    e=[(x,y)for x in (100,300,450) for y in (4,8,15)]
    # Discrete bins preserve the sign and isolate the decision band.
    rows={};M=np.full((9,8),np.nan)
    for v in t:
        i=e.index((int(v['height_um']),int(float(v['extra_mm']))));j=a.index(float(v['theta_deg']))
        M[i,j]=v['h28w_including_prop_db']*1000
        rows[i,j]=v
    assert np.all(np.isfinite(M))
    palette=ListedColormap([TEAL,'#7FC6B7','#C3E7DE','#F2F4F5','#F9DCC3','#F2AB7C',ORANGE])
    norm=BoundaryNorm([-1000,-35,-15,-5,5,40,100,1000],palette.N)
    ax.grid(False)
    ax.pcolormesh(np.arange(9)-.5,np.arange(10)-.5,M,cmap=palette,norm=norm,ec='white',linewidth=1)
    for (i,j),v in rows.items():
        value=M[i,j];text=f'{value:.0f}'.replace('-','−')
        if abs(value)<.5:text='≈0'
        ax.text(j,i,text,color='white' if norm(value) in [0,6] else INK,fontsize=9.35,ha='center',va='center',weight='bold' if value< -5 else 'normal')
        if v['sign_disagreement']:ax.text(j+.31,i-.17,'*',ha='center',va='center',fontsize=12,color=INK,weight='bold')
    for y in [2.5,5.5]:ax.axhline(y,color='white',lw=3.5)
    ax.set(ylim=(8.5,-.5),xlim=(-.5,7.5),xticks=range(8),xticklabels=[f'{x:g}°' for x in a],
         yticks=range(9),yticklabels=[str(y) for x,y in e],xlabel='投影转角')
    for i,x in enumerate([100,300,450]):ax.text(-1.78,1+3*i,str(x),ha='center',va='center',fontsize=10.6,color=INK,weight='bold')
    ax.text(-1.75,-.98,'高 / μm',color=SUB,ha='center',fontsize=9.5)
    ax.text(-.74,-.98,'d / mm',color=SUB,ha='center',fontsize=9.5)
    for x,c,s in [(.055,TEAL,'F3 更低'),(.362,MUTED,'差值 ±5 内'),(.74,ORANGE,'E 更低')]:
        ax.text(x,1.053,s,transform=ax.transAxes,weight='bold',color=c,fontsize=9.5,ha='left')
    ax.set_frame_on(False);ax.tick_params(length=0)
    ax.add_patch(Rectangle((.5,2.5),1,3,ec=INK,fc='none',lw=1.75,zorder=5))
    v=[rows[j,1] for j in [3,4,5]]
    assert [u['pair'] for u in v]==['foot12','foot13','foot14']
    bx.axhline(0,color=MUTED,ls='--',lw=.8)
    bx.grid(axis='x',visible=False)
    vals=[]
    for l,m,name,col,off in [('s28w','o','近轴',TEAL,-.065),('h28w','D','前向根',BLUE,.065)]:
        x=np.arange(3)+off;y=[u[l+'_including_prop_db']*1000 for u in v]
        vals+=y
        bx.plot(x,y,m,ms=7.6,color=col,markeredgecolor='white',markeredgewidth=.65,label=name,zorder=3)
    bx.set(xlim=(-.47,2.47),xticks=[0,1,2],xticklabels=['4','8','15'],
        ylim=(min(-80,min(vals)-9),max(60,max(vals)+9)),xlabel='每侧增加长度 d / mm',ylabel='F3 − E（千分之一 dB）')
    bx.legend(ncol=2,bbox_to_anchor=(0,1.025),loc='lower left',columnspacing=1.3,handletextpad=.35,borderaxespad=0)
    save(fig,'37_footprint','左图为前向根模型 h28w，星号标出与近轴模型符号不同的 '+str(small)+' 组。黑框见右图。弯曲半径 15 mm。仅比较局部光学代价，不代表附近路线允许替换。',t)
if __name__=='__main__':render('--layout' in sys.argv)

