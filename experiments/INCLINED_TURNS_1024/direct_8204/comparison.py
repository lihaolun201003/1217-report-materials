"""Compare precomputed runs. Recheck the hashes and the exact budget tradeoff."""
import csv
from pathlib import Path
from figure import style,plt,Line2D,INK,MUTED,TEAL,GRID,AMBER,COOL
from board import read,require,sha,BASE

ROOT=Path(__file__).resolve().parent

def measure(f):
    baseline=read(f/'baseline.json')
    cfg=read(f/'settings.json')
    p=read(f/'planar/validation.json')
    d=f/'result'
    a=read(d/'ablation.json')
    budget=read(f/'budget.json')
    plan=budget['solution']
    require(sha(BASE)==baseline['board_sha256']==p['source_sha256']==cfg['source_sha256'],'source')
    require(sha(f/'planar/routes_spatial.json')==a['source_sha256']==p['board_sha256'],'common board')
    require(sha(d/'catalogue.json')==budget['catalogue_sha256'],'catalogue')
    require(a['initial_lifts']==p['lifts'] and p['clearance']['pass_'],'planar geometry')
    seq=[s.split() for s in (f/'routing.log').read_text().splitlines() if ' changes ' in s]
    require(seq[0][0]=='-1' and int(seq[-1][0])==len(seq)-2,'routing log')
    require(min(int(x[4]) for x in seq)==p['lifts'],'best planar')
    if cfg['stop']:
        require(all(int(x[4])>cfg['stop'] for x in seq[:-1]) and p['lifts']<=cfg['stop'],'first crossing')
    def valid(path):
        data=read(path/'validation.json')
        require(data['board_sha256']==sha(path/'routes_ramp.json'),'hash')
        require(data['source_sha256']==p['board_sha256'],'input')
        require(data['routes']==1024 and data['port_poses']==2048,'ports')
        require(not data['same_plane_crossings'] and data['clearance']['pass_'],'geometry')
        return data
    c=valid(d/'control')
    t=valid(f/'target')
    w=valid(d)
    require(w['lifts']<=t['lifts']<=c['lifts'],'order')
    require(c['lifts']-w['lifts']==a['incremental_lifts_saved'],'net')
    require(t['lifts']==plan['lifts']<=budget['limit'] and plan['curved_lifts']==t['simultaneous_turns'],'target')
    require(all(x['lifts']>budget['limit'] for x in budget['frontier'] if x['curved_lifts']<plan['curved_lifts']),'minimality')
    require(set(c['selected'])<=set(t['selected']),'control changes must be preserved in these four examples')
    return dict(run=f.name,seed=cfg['seed'],step=cfg['step'],sweeps=len(seq)-1,baseline=baseline['lifts'],
                constructed=int(seq[0][4]),planar=p['lifts'],windows=a['windows'],candidates=a['candidates'],
                control=c['lifts'],target=t['lifts'],min_curved=plan['curved_lifts'],open=w['lifts'],
                curved_open=w['simultaneous_turns'],net=c['lifts']-w['lifts'],
                control_dz_mm=round(c['total_abs_dz_mm'],4),target_dz_mm=round(t['total_abs_dz_mm'],4),
                open_dz_mm=round(w['total_abs_dz_mm'],4),target_mm=round(t['length_mm'],5),
                open_mm=round(w['length_mm'],5),target_sha256=t['board_sha256'])

def plot(rows):
    a=rows[0]
    front=read(ROOT/'study/A/budget.json')['frontier']
    x=[v['curved_lifts'] for v in front]
    y=[v['lifts'] for v in front]
    k=a['min_curved']
    style()
    fig=plt.figure(figsize=(15.6,8.6),facecolor='white')
    def text(x,y,msg,size,weight='normal',color=INK,**kw):
        fig.text(x,y,msg,fontsize=size,fontweight=weight,color=color,va='center',**kw)
    def line(x1,y1,x2,y2,color=GRID,lw=1.25):
        fig.add_artist(Line2D([x1,x2],[y1,y2],color=color,lw=lw,transform=fig.transFigure))
    text(.046,.94,'1024 路三维布线     /     从原板重新求解',14,'bold',TEAL)
    text(.955,.94,'同层交叉  0     ·     净距违规  0     ·     最小半径  15 mm',13,'bold',MUTED,ha='right')
    text(.044,.845,f"升降从 {a['baseline']} 次降至 {a['target']} 次",31,'bold')
    text(.955,.845,f"减少 {a['baseline']-a['target']} 次     /     降幅 {1-a['target']/a['baseline']:.1%}",19,'bold',TEAL,ha='right')
    line(.046,.778,.955,.778)
    text(.046,.715,'每一步减少了多少次升降？',17,'bold')
    text(.498,.715,f"在同一批候选中，至少用 {k} 处弯中升降才能达标",17,'bold')
    stages=[('原始零交叉布局',a['baseline']),('重选路径与高度',a['planar']),('仅在直段合并升降',a['control']),('允许弯中升降',a['target'])]
    for i,(label,val) in enumerate(stages):
        h=.612-.113*i
        color=TEAL if i==3 else INK
        text(.046,h,label,15,'bold' if i==3 else 'normal',color)
        text(.306,h,str(val),23,'bold',color,ha='right')
        if i:text(.42,h,'−'+str(stages[i-1][1]-val),16,'bold',AMBER if i==3 else MUTED,ha='right')
        if i<3:line(.046,h-.055,.42,h-.055)
    text(.046,.184,f"最后两组累计垂向行程相同，均为 {a['target_dz_mm']:.1f} mm。",12,color=MUTED)
    line(.462,.178,.462,.673)
    ax=fig.add_axes([.558,.26,.39,.37])
    ax.grid(True,axis='y',linewidth=.85,color=GRID)
    ax.set_axisbelow(True)
    ax.tick_params(length=0,pad=7,labelsize=11)
    ax.set_xticks([0,5,10,15,18,21])
    ax.set_yticks([2170,2175,2180,2185,2190])
    ax.set_xlabel('弯中升降处数')
    ax.set_ylabel('整板升降次数')
    ax.set_xlim(-.6,21.8)
    ax.set_ylim(2167.5,2191)
    ax.plot(x,y,'o-',color=TEAL,lw=2.8,markersize=5)
    ax.axhline(a['target'],ls=(0,(4,3)),color=AMBER,lw=1.4)
    ax.vlines(k,2167.5,a['target'],color=AMBER,linestyles='dashed',lw=1.3)
    for i,xy,col in [(0,(12,7),INK),(k,(10,11),AMBER),(x.index(a['curved_open']),(-25,-6),TEAL)]:
        ax.scatter(x[i],y[i],s=120,color=col,edgecolors='white',lw=1.5,zorder=4)
        ax.annotate(f"{x[i]} 处 · {y[i]} 次",(x[i],y[i]),xytext=xy,textcoords='offset points',
                    fontsize=12,ha='right' if xy[0]<0 else 'left',weight='bold',color=col)
    line(.046,.128,.955,.128)
    text(.046,.079,f"A 组   /   固定 {a['planar']} 次布局，检查 {a['windows']} 个窗口，保留 {a['candidates']} 个候选。",13,'bold',INK)
    text(.955,.079,'最少处数仅适用于这组布局与候选。',12,color=MUTED,ha='right')
    fig.savefig(ROOT/'summary.png',dpi=160)
    plt.close(fig)

if __name__=='__main__':
    rows=[measure(ROOT/'study'/k) for k in ['A','B','C','B80']]
    with (ROOT/'results.csv').open('w',encoding='utf-8-sig',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)
    plot(rows)
