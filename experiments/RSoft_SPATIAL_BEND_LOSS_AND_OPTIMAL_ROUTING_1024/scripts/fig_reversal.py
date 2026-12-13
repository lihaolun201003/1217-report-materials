"""Output-port versus launch-port effects at event 581, in native values."""
from figstyle import *
D=NR/'planar_crossing/curved/swapped'
def panel(ax,a,key,caption,lim,digits):
    x=[22,26,30,34]
    z=np.array([[float(a[u,v][key]) for v in x] for u in x])
    mx=lim or max(abs(z.max()),abs(z.min()))
    ax.grid(False)
    ax.imshow(z,cmap=DIV,vmin=-mx,vmax=mx)
    ax.set_xticks(range(4),x);ax.set_yticks(range(4),x)
    ax.set(xlabel='出口跨度  v  (μm)',ylabel='入口跨度  u  (μm)')
    ax.tick_params(length=0,pad=6)
    for x1 in ax.spines.values():x1.set_visible(False)
    for i,j in np.ndindex(z.shape):
        value=z[i,j]
        ax.text(j,i,f'{value:+.{digits}f}'.replace('-','−'),ha='center',va='center',fontsize=10.5,
           color=INK if abs(value)<mx*.55 else 'white',weight='bold' if i==j else 'normal')
    for j in [.5,1.5,2.5]:
        ax.axvline(j,lw=1.7,c='white');ax.axhline(j,lw=1.7,c='white')
    label(ax,caption,y=1.075)
    return np.max(abs(z))
def plot():
    rows=cread(D/'swapped.csv')
    a={(int(r['entry']),int(r['exit'])):r for r in rows if float(r['dx_um'])==.25}
    b=[r for r in rows if float(r['dx_um'])==.175]
    assert len(a)==16 and len(b)==4
    fig=head(39,'交叉事件   /   端口配对','交换入口与出口，基模和三导模的结果有何不同？',
       'G4 第 581 个交叉点  ·  第 723 路减第 743 路，单位 dB  ·  左图两路均取 (u, v)，中图与右图将 743 路改取 (v, u)。')
    keys=['delta_fund_db','swapped_fund_db','swapped_guided_db']
    titles=['A   基模，跨度顺序相同','B   基模，交换端口跨度','C   三导模，交换端口跨度']
    for i,(key,title) in enumerate(zip(keys,titles)):
        ax=fig.add_axes([.061+.318*i,.259,.256,.423])
        hi=panel(ax,a,key,title,None,[4,4,3][i])
        sub=max(abs(float(r[key])) for r in b)
        fig.text(.189+.318*i,.14,'最大绝对差   '+f'{hi:.4f}'+'   /   '+f'{sub:.4f}',ha='center',
                 color=[INK,TEAL,INK][i],weight='bold',fontsize=10.5)
    save(fig,'39_crossing_ports','三图各用独立色阶，橙负绿正。矩阵采用 Δx = 0.25 μm，下方列该网格及 0.175 μm 复核点的最大绝对差。三导模的收发模式集合不对称。',rows)
if __name__=='__main__':plot()
