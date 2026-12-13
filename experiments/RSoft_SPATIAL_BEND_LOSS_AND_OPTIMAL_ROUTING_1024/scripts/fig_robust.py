"""Paired comparison of fixed-count alternatives under 32 matched profiles."""
from figstyle import *
D=MILP/'robust32'
def plot():
    v=cread(D/'scenarios.csv')
    assert len(v)==32
    for r in v:assert all(float(r[t+'_peak_gain_db'])==0 for t in ['R3','R4'])
    f=head(49,'稳健性分析   /   固定 1778 次','牺牲部分名义收益，换取 32 个情景中更高的最低收益',
        '每个点都与同一情景下的 O0 比较。两方案只使用数据齐全的候选，且所有情景中的最坏通道损耗均与原板持平。',size=(13.6,7.65))
    # Panel A keeps the 32 paired observations in shared rank order.
    a=f.add_axes([.102,.185,.452,.526])
    label(a,'A    按 R3 的平均损耗降幅从小到大排列',y=1.05)
    rows=sorted(v,key=lambda r:float(r['R3_mean_gain_db']))
    x=np.arange(1,33);y,z=[np.array([float(r[k+'_mean_gain_db'])*1000 for r in rows]) for k in ('R3','R4')]
    a.set(xlim=(.2,32.9),ylim=(-.15,5.25),xticks=[1,4,8,12,16,20,24,28,32],yticks=np.arange(6),xlabel='情景序号（按 R3 排序）',ylabel='相对 O0 的平均损耗降幅  /  mdB')
    a.vlines(x,np.minimum(y,z),np.maximum(y,z),lw=1.6,color='#B3C5CE',zorder=2)
    a.scatter(x,y,s=31,c=ORANGE,edgecolor='white',lw=.6,zorder=3,label='R3   名义均值优先')
    a.scatter(x,z,s=31,c=TEAL,marker='D',lw=.6,edgecolor='white',zorder=4,label='R4   最小收益优先')
    a.legend(loc='upper left',frameon=False,borderpad=.15,fontsize=9.7,labelspacing=.8,handletextpad=.3)
    a.axhline(min(z),c=TEAL,ls='--',lw=.9,alpha=.7)
    halo(a.text(16,2.28,'R4 最小降幅   2.554',color=TEAL,fontsize=10.2,fontweight='bold'))
    halo(a.text(3.2,.09,'R3 最小降幅   0.074',ha='left',color=ORANGE,fontsize=10.2,fontweight='bold'))
    a.xaxis.grid(False)
    # Panel B shows actual paired examples without a second sort.
    b=f.add_axes([.625,.193,.325,.51]);plain(b)
    label(b,'B    五种情景中的降幅  /  mdB',y=1.067)
    data={r['scenario']:r for r in v}
    select=[('v3','名义预算'),('h24w_contrast_minus','前向 24 · 折差 −'),('h28w_contrast_minus','前向 28 · 折差 −'),('contrast_minus','局部 · 折差 −'),('width_plus','局部 · 芯宽 +')]
    cols=[(0.,'情景',INK),(.709,'R3',ORANGE),(.996,'R4',TEAL)]
    for x0,t,c in cols:b.text(x0,.963,t,c=c,ha='left' if x0==0 else 'right',transform=b.transAxes,weight='bold',fontsize=10.9)
    for i,(key,title) in enumerate(select):
        row=data[key];y0=.854-i*.116
        b.plot([0,1],[y0+.068]*2,color=LITE,transform=b.transAxes,lw=.9)
        b.text(0,y0,title,c=INK,va='center',transform=b.transAxes,fontsize=10.5)
        for x0,t,c in cols[1:]:
            b.text(x0,y0,f"{1000*float(row[t+'_mean_gain_db']):.3f}",ha='right',va='center',color=c,fontsize=10.9,transform=b.transAxes,weight='bold')
    b.plot([0,1],[.324]*2,color=INK,transform=b.transAxes,lw=.8)
    b.text(0,.225,'平均改善不能保证每条路线都变好',color=INK,transform=b.transAxes,fontsize=11.6,weight='bold')
    b.text(0,.116,'R4 名义条件下有 185 路改善、200 路变差。',color=SUB,transform=b.transAxes,fontsize=10.25)
    b.text(0,.016,'第 742 路在一项扰动下增加 0.30184 dB。',color=SUB,transform=b.transAxes,fontsize=10.25)
    raw=[dict(plot_rank=i,**r) for i,r in enumerate(rows,1)]
    raw.extend([dict(plot_rank=None,scenario=r['worst_profile'],type='largest penalty',**r) for r in cread(D/'R4/route_risk.csv') if r['route_id']=='742'])
    save(f,'49_robust_gain','1 mdB 等于 0.001 dB。前向 24、28 为两档谱元分辨率，局部为同网格差分。情景不带概率权重，最低收益限于这 32 个已计算条件。',raw)
if __name__=='__main__':plot()
