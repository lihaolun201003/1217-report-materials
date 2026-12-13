"""Signed semi-vector polarization contrasts, with raw modal balance."""
import figstyle as fs
from figstyle import *
D=NUM/'symmetry/traces'
def plot(preview=False):
    if preview:fs.FIG=S/'provisional_figures'
    rows=cread(D/'profile.csv')
    snaps=cread(D/'balance.csv')
    levels=['M']
    assert all(any(r['tier']==t for r in rows) for t in levels)
    fig=head(40,'偏振控制   /   穿弯长坡','第 897 路内部的偏振差，出口还保留了多少？',
       '2177 方案  ·  相同基模文件，半矢量 Y 减 X  ·  左图为去嵌损耗差，右图为按入射功率归一化的带符号功率差。')
    axes=[fig.add_axes([.101,.469-.262*i,.487,.191]) for i in range(2)]
    with np.load(D/'M_897.npz') as g:
        seq=g['sequence'];b=(g['bounds']-100.)/1.e3
    for i,(key,caption) in enumerate([('fund_mdB','基模'),('guided_mdB','三导模')]):
        ax=axes[i]
        for j,step in enumerate(seq):
            if max(abs(step[1:]))>1.e-8:ax.axvspan(b[j],b[j+1],color=PALE,lw=0,zorder=.01)
        ax.axhline(0,c=MUTED,lw=.7,zorder=1.6)
        for t in levels:
            sel=[r for r in rows if r['tier']==t]
            u=[float(r['s_mm']) for r in sel];v=[float(r[key]) for r in sel]
            ax.plot(u,v,c=TEAL if t=='U' else ORANGE,lw=1.22,ls='-' if t=='U' else (0,(3,1.7)),label=t+' 级')
            k=int(np.argmax(np.abs(v)));ax.plot(u[k],v[k],'o',c=TEAL if t=='U' else ORANGE,ms=4.3,mec='white',mew=.45)
        ax.set_xlim(-.1,19.4);ax.margins(y=.12);ax.set_xticks([0,3,6,9,12,15,18])
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4));ax.set_ylabel(caption+'  (mdB)')
        if not i:ax.tick_params(labelbottom=False);ax.legend(ncol=2,loc='upper left')
        else:ax.set_xlabel('相对组合件入口的真实弧长  (mm)')
    label(axes[0],'A   沿传播方向的偏振差',y=1.215)
    ax=fig.add_axes([.708,.255,.237,.39])
    order=['delta_P0','delta_Px','delta_Py','delta_Pg','delta_Pwin']
    labs=['基模','奇模 x','奇模 y','三导模','窗口']
    ys=np.arange(5)[::-1]
    vals=np.array([[float(r[k])*1.e3 for k in order] for t in levels for r in snaps if r['at']=='internal_peak' and r['tier']==t])
    amp=max(np.max(abs(vals)),1.e-4)
    for ix,t in enumerate(levels):
        dy=0 if len(vals)==1 else .16-ix*.32
        j=ys+dy
        c=TEAL if t=='U' else ORANGE
        ax.barh(j,vals[ix],color=c,height=.24,lw=0)
        for h,z in zip(j,vals[ix]):
            ax.text(z+np.sign(z or 1)*.05*amp,h,('%+.3f'%z).replace('-','−'),color=c,fontsize=9.,va='center',ha='left' if z>=0 else 'right')
    ax.set_xlim(-1.61*amp,1.61*amp)
    ax.set_yticks(ys,labs);ax.set_ylim(-.58,4.58)
    ax.axvline(0,c=MUTED,lw=.8)
    ax.set_xlabel('功率差  (‰)')
    ax.yaxis.grid(False);ax.xaxis.set_major_locator(MaxNLocator(nbins=4))
    label(ax,'B   基模差异最大处的功率分配',x=-.21,y=1.145)
    summary='    '.join(t+' 级  '+f'{float(r["arc_station_um"])/1e3:.3f} mm' for t in levels for r in snaps if r['tier']==t and r['at']=='internal_peak')
    fig.text(.819,.681,summary,ha='center',va='center',fontsize=9.5,color=MUTED)
    save(fig,'40_axis_balance','浅色区为圆弧，直段与出入口参考区保留白底。1 mdB = 0.001 dB。右图取 M 级沿程基模损耗差绝对值最大处。半矢量结果只用于敏感性分析。',rows)
if __name__=='__main__':plot('--layout' in sys.argv)
