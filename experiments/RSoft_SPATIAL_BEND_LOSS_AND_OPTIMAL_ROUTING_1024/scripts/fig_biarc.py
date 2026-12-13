"""Reproduce the local oscillation and verify the complex plane identity."""
from figstyle import *
from scipy.signal import find_peaks
D=ME/'vertical'
def check():
    a=cread(D/'arclength_scan.csv')
    rows=[];summary=[];xx=[]
    for lev in ('s28w','h28w','h32w'):
        sel=[r for r in a if r['level']==lev]
        for row in sel:
            q=lambda k:float(row[k])
            z=lambda k:q(k+'_re')+1j*q(k+'_im')
            rest=z('fund')+z('oddX')+z('complement')
            o=z('oddY')
            observed=abs(z('actual'))**2
            averaged=abs(rest)**2+abs(o)**2
            assert abs(z('actual')-rest-o)<1.e-11
            assert abs(q('fund_db')+10*math.log10(observed/q('reference_power')))<1.e-11
            assert abs(q('oddY_dephased_db')+10*math.log10(averaged/q('reference_power')))<1.e-11
            assert abs(abs(o)-q('middle_oddY'))<1.e-10
            assert abs(q('height_um')-30000*(1-math.cos(q('half_arc_um')/15000)))<1e-8
            assert abs(z('complement'))<=q('middle_complement')+1.e-10
        d=np.array([[float(r[k]) for k in ['half_arc_um','fund_db','middle_oddY','oddY_dephased_db','height_um']]
            for r in sel if r['anchor']=='False'])
        assert np.array_equal(np.diff(d[:,0]),np.full(len(d)-1,5.))
        p=find_peaks(d[:,1],distance=58,prominence=.03)[0]
        q=find_peaks(d[:,2],distance=58,prominence=.002)[0]
        assert len(p)==len(q)==8
        for u,v in zip(p,q):
            rows.append(dict(level=lev,loss_peak_half_arc_um=d[u,0],peak_db=d[u,1],height_um=d[u,4],
                 odd_peak_half_arc_um=d[v,0],peak_middle_oddY=d[v,2],shift_um=d[v,0]-d[u,0]))
        summary.append(dict(level=lev,step_um=5,n=len(d),number_of_peaks=len(p),max_abs_peak_separation_um=max(abs(d[p,0]-d[q,0])),
                 median_spacing_um=np.median(np.diff(d[p,0])),correlation=np.corrcoef(d[:,1],d[:,2])[0,1]))
        if lev=='h28w':xx=d
    cwrite(D/'peaks.csv',rows);cwrite(D/'periods.csv',summary)
    return xx,rows,summary
def render():
    d,peaks,meta=check()
    cases=cread(D/'sensitivity.csv')
    data={int(v['height_um']):v for v in cases}
    z=next(r for r in meta if r['level']=='h28w')
    g=next(r for r in cread(D/'changes.csv') if r['level']=='h28w' and int(r['from_um'])==200)
    fig=head(34,'双圆弧   /   模态干涉','升降高度增大时，基模附加损耗为何反复起伏',
        f"按单个圆弧的弧长等间距扫描，8 个损耗峰之间的中位间隔为 {z['median_spacing_um']:.0f} μm。各峰距中点垂向奇模功率峰不超过 {z['max_abs_peak_separation_um']:.0f} μm。",size=(13.15,7.5))
    ax=fig.add_axes([.095,.453,.47,.225]);bx=fig.add_axes([.095,.211,.47,.172],sharex=ax)
    cx=fig.add_axes([.684,.265,.248,.413])
    label(ax,'A   固定半径 15 mm，只改变两段等长圆弧的长度',y=1.324)
    label(cx,'B   两个相邻层高的比较',y=1.175,x=-.15)
    t=d[:,0]*.001
    ax.plot(t,d[:,1],lw=1.9,color=BLUE,label='连续复场')
    ax.plot(t,d[:,3],lw=1.4,color=ORANGE,ls='--',label='去掉中点 Y 奇模交叉项')
    ax.scatter([float(q['half_arc_um'])*.001 for q in cases],[float(q['lab_db']) for q in cases],
                  s=38,ec='white',lw=.7,color=INK,zorder=5,label='笛卡尔原生')
    bx.plot(t,d[:,2]*100,color=TEAL,lw=1.65)
    for p in [r for r in peaks if r['level']=='h28w']:
        for a in (ax,bx):a.axvline(p['loss_peak_half_arc_um']*.001,color=LITE,zorder=0,lw=1,ls='--')
    for a in (ax,bx):a.grid(axis='x',visible=False)
    ax.set(ylim=(0,.265),yticks=[0,.08,.16,.24],ylabel='附加损耗 / dB')
    ax.legend(loc='lower left',ncol=3,bbox_to_anchor=(-.027,1.015),columnspacing=1,handletextpad=.45,fontsize=9.25)
    ax.tick_params(labelbottom=False)
    bx.set(xlim=(0,3.32),ylim=(0,1.56),yticks=[0,.5,1.,1.5],xlabel='单段圆弧弧长 / mm',ylabel='中点奇模功率 / %')
    xx=np.arange(2)
    tags=[200,250]
    for j,(k,col) in enumerate([('fund_db',BLUE),('oddY_dephased_db',ORANGE)]):
        y=[float(data[u][k]) for u in tags]
        cx.bar(xx+(j-.5)*.32,y,color=col,width=.28)
        for x,v in zip(xx+(j-.5)*.32,y):cx.text(x,v+.003,f'{v:.4f}',ha='center',color=col,fontsize=9.8,weight='bold')
    cx.set(xlim=(-.55,1.55),xticks=xx,xticklabels=['200','250'],ylim=(0,.162),yticks=np.arange(0,.161,.04),xlabel='升降高度 / μm',ylabel='基模附加损耗 / dB')
    cx.grid(axis='x',visible=False)
    cx.text(-.15,1.07,'蓝色保留相干项，橙色为消相干诊断',transform=cx.transAxes,fontsize=9.6,color=SUB)
    cx.text(.43,-.224,f"损耗差由 {float(g['difference_db']):+.4f} 变为 {float(g['oddY_dephased_diff_db']):+.4f} dB",transform=cx.transAxes,ha='center',fontsize=10.2,weight='bold',color=INK)
    save(fig,'34_vertical_modes','曲线来自独立 h28w 复场模型，黑点为十种高度的 BeamPROP 求解。消相干只在功率表达式中去掉一项，未改变器件或重新发射。',cread(D/'sensitivity.csv'))
if __name__=='__main__':render()

