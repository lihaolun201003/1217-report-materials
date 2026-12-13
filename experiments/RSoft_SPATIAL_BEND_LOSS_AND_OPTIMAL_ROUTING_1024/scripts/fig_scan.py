"""Figures 06-09 from controlled matched-geometry pairs. No smoothing or unmeasured labels."""
from figstyle import *
import matplotlib.tri as mtri
from matplotlib.ticker import MultipleLocator
from collections import defaultdict
import argparse
COLORS={'E':TEAL,'F':ORANGE,'D':PURPLE}
TITLES={'E':'E   倾斜双圆弧','F':'F   穿弯长坡','D':'D   两次升降'}
SYMS={'E':'o','F':'s','D':'^'}
def data(provisional):
    if provisional:
        import figstyle
        figstyle.FIG=S/'provisional_figures'
        root=S/'partial';name='FFT_M';note='独立标量 FFT · M 网格 · 布局预览'
    else:
        root=SCANS;name='FFT_F';note='独立标量分步傅里叶 · F 网格'
    d=[]
    for q in cread(root/'controlled_observations.csv'):
        if q['model']!=name or q['canonical']!='True' or q['family']=='Dhalf' or float(q['height_um'])<=0:continue
        t=dict(q)
        for k in ['theta_deg','height_um','R_mm','fund_db','guided_db','length_mm','propagation_db']:t[k]=float(t[k])
        d.append(t)
    assert len([x for x in d if x['family']=='E'])==77
    return d,note
def handle(k):
    return Line2D([],[],color=COLORS[k],lw=1.7,marker=SYMS[k],mfc='white',ms=5,mew=1.25,label=TITLES[k])
def plot(ax,sel,family,x,y):
    items=sorted((t for t in sel if t['family']==family),key=lambda t:t[x])
    if not items:return
    assert len({t[x] for t in items})==len(items)
    c=COLORS[family]
    ax.plot([t[x] for t in items],[t[y] for t in items],color=c,lw=1.7,zorder=2)
    for kind in ('initial','adaptive'):
        arr=[t for t in items if t['dataset']==kind]
        if arr:ax.scatter([t[x] for t in arr],[t[y] for t in arr],marker=SYMS[family],facecolor=c if kind=='initial' else 'white',
                   edgecolor=c,linewidths=1.35,s=20,zorder=4)
def slices(d,base,number):
    by_height=number==6
    x='height_um' if by_height else 'theta_deg'
    fixed='theta_deg' if by_height else 'height_um'
    cases=[5,30,60] if by_height else [50,250,450]
    txt='升降高度  Δz (μm)' if by_height else '水平转角  θ (°)'
    tick=[50,150,250,350,450] if by_height else [5,15,30,45,60,75,90]
    f='θ = {}°' if by_height else 'Δz = {} μm'
    selected=[q for q in d if q['family'] in ('E','F') and q['R_mm']==15 and q[fixed] in cases]
    title='同一空间半径下，升降更高并不总会增加损耗' if by_height else '水平转角相同，两种空间结构的模式转换程度不同'
    if not by_height:title='转弯角度改变时，两种结构的损耗都可能出现起伏'
    fig=head(number,'受控扫描  /  '+('高度' if by_height else '转角'),title,
             f'{base}。空间半径固定为 15 mm，每组 E、F 的起止位置与切向一致。')
    fig.legend(handles=[handle(k) for k in 'EF'],loc='center right',bbox_to_anchor=(.956,.832),ncol=2,columnspacing=1.6)
    for j,t in enumerate(cases):
        sel=[q for q in selected if q[fixed]==t]
        for row,(key,text) in enumerate([('fund_db','基模附加损耗 (dB)'),('guided_db','全导模附加损耗 (dB)')]):
            a=fig.add_axes([.083+.306*j,.513-.315*row,.255,.192])
            a.grid(axis='x',visible=False)
            for family in ['F','E']:plot(a,sel,family,x,key)
            if row==0:label(a,chr(97+j)+'    '+f.format(t),y=1.11)
            ytop=math.ceil(max(v[key] for v in selected)*10+.28)/10.
            step=.2 if ytop>=.6 else .1
            a.set(xticks=tick,ylim=(-.003,ytop),yticks=np.arange(0,ytop+.001,step))
            a.set_xlim((30,470) if by_height else (1.5,93.5))
            if j==0:a.set_ylabel(text)
            if row==1:a.set_xlabel(txt)
    identifier='06_height' if by_height else '07_turn_angle'
    save(fig,identifier,'实心为初始点，空心为加密点。连线仅供辨认趋势。曲线已去嵌匹配直波导，未计长度损耗。扫描含非布线层高或不符合原长坡规则的物理对照。',selected)
def radius(d,base):
    cases=[(30,250),(60,450)]
    rows=[q for q in d if q['family'] in ('E','F') and (q['theta_deg'],q['height_um']) in cases]
    fig=head(8,'受控扫描  /  半径','扩大弯曲半径后，基模损耗在大半径端仍有波动',
        f'{base}。每个半径下重新对齐 E、F 端点，跨半径对比的总长度随结构变化。')
    fig.legend(handles=[handle(k) for k in 'EF'],loc='center right',bbox_to_anchor=(.955,.829),ncol=2)
    for j,(theta,H) in enumerate(cases):
        x=.087+j*.466
        chosen=[r for r in rows if r['theta_deg']==theta and r['height_um']==H]
        for m in [0,1]:
            a=fig.add_axes([x,.433 if not m else .19,.395,.265 if not m else .18])
            for k in 'FE':
                group=[r for r in chosen if r['family']==k]
                for r in group:r['conversion_db']=r['fund_db']-r['guided_db']
                plot(a,group,k,'R_mm','conversion_db' if m else 'fund_db')
            if not m:label(a,'ab'[j]+f'    θ = {theta}°    /    Δz = {H} μm',y=1.08)
            a.set(xlim=(13.5,51.5),xticks=[15,20,25,30,40,50])
            if not m:
                a.set_ylim(-.004,math.ceil(max(r['fund_db'] for r in rows)*20+0.2)/20)
                a.yaxis.set_major_locator(MaxNLocator(4))
                a.tick_params(labelbottom=False)
            else:
                a.axhline(0,color=MUTED,lw=.8)
                a.set_ylim(-.002,math.ceil(max(r['fund_db']-r['guided_db'] for r in rows)*100+1)/100)
                a.set_xlabel('空间半径  R (mm)')
                a.yaxis.set_major_locator(MaxNLocator(3))
            if j==0:a.set_ylabel('模态差值 (dB)' if m else '基模附加损耗 (dB)')
    save(fig,'08_radius','下图为基模与全导模损耗之差，用于反映其他导模承载的功率。实心为初始点，空心为加密点。各圆弧半径统一变化，部分超出原路由器编码范围。',rows)
def surface(d,base):
    raw=[r for r in d if r['family'] in ('E','F') and r['R_mm']==15]
    by=defaultdict(dict)
    for q in raw:by[q['pair']][q['family']]=q
    stock=[]
    for k,q in by.items():
        e=q['E'];f=q['F']
        stock.append(dict(pair=k,degree=e['theta_deg'],height_um=e['height_um'],level=e['model'],round=e['dataset'],
             E_db=e['fund_db'],F_db=f['fund_db'],F_minus_E_db=f['fund_db']-e['fund_db'],
             E_id=e['id'],F_id=f['id'],E_sha=e['result_sha256'],F_sha=f['result_sha256']))
    x=np.array([r['degree'] for r in stock]);y=np.array([r['height_um'] for r in stock])
    assert len(stock)==62 and len(set(zip(x,y)))==len(x)
    tri=mtri.Triangulation((x-5)/85,(y-50)/400)
    draw=mtri.Triangulation(x,y,tri.triangles)
    writerows('09_triangles',[dict(i=int(i),j=int(j),k=int(k)) for i,j,k in tri.triangles])
    for i,r in enumerate(stock):r['index']=i
    fig=head(9,'受控扫描  /  高度与转角','高度和转角共同影响损耗，峰谷位置随构形改变',
             f'{base}。62 对，R = 15 mm。圆点为计算点，底色为三角网格内的线性插值。')
    for j,(key,title) in enumerate([('E_db','倾斜双圆弧 E'),('F_db','穿弯长坡 F'),('F_minus_E_db','差值 F − E')]):
        z=np.array([r[key] for r in stock]);vmax=math.ceil(max(z)*(20 if j==0 else 10))/(20 if j==0 else 10)
        vmin=min(0.,math.floor(min(z)*20)/20)
        scale=np.linspace(vmin,vmax,57)
        left=.082+.308*j
        ax=fig.add_axes([left,.308,.254,.38])
        fill=ax.tricontourf(draw,z,levels=scale,cmap=SEQ)
        for a in getattr(fill,'collections',[]):a.set_edgecolor('face')
        ax.scatter(x,y,facecolors='white',edgecolors=INK,linewidths=.7,zorder=6,s=10,clip_on=False)
        ax.grid(False)
        ax.set(xlim=(5,90),ylim=(50,450),xticks=[5,15,30,45,60,75,90],yticks=[50,150,250,350,450],xlabel='水平转角 (°)')
        if j==0:ax.set_ylabel('升降高度 (μm)')
        label(ax,'abc'[j]+'    '+title,y=1.095)
        c=fig.add_axes([left,.169,.254,.016]);bar=fig.colorbar(fill,cax=c,orientation='horizontal')
        bar.set_ticks(np.linspace(vmin,vmax,5))
        bar.ax.xaxis.set_major_formatter(FuncFormatter(lambda x,p:f'{x:.3f}'.rstrip('0').rstrip('.') if abs(x)>1.e-6 else '0'))
        c.tick_params(labelsize=8.8)
    save(fig,'09_response_surface','各面板色标独立，单位为 dB，均为基模附加损耗。稀疏区域可能漏掉窄峰。插值仅供显示，不产生数据库记录或 MILP 系数。',stock)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--layout',action='store_true');p.add_argument('nums',nargs='*',type=int)
    a=p.parse_args()
    arr,desc=data(a.layout)
    for n in a.nums or [6,7,8,9]:
        if n in [6,7]:slices(arr,desc,n)
        elif n==8:radius(arr,desc)
        elif n==9:surface(arr,desc)
