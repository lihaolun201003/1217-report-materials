"""Projection differences and numerical tests on the 32 explicitly selected local contacts."""
from plot_style import *
ROOT=JOB/'curve_review_03'
def submit(name):
    return feed(name,[(name,'role_figure.py',[],['figures.json','B16_projection_checks.pdf','B16_projection_checks.png','checks.json','sources.csv'],
       dict(lane='post',priority=9.27,ram=419,deps=['board_curve_review_03']))])
def run():
    files=[ROOT/'summary.csv',ROOT/'pivots.csv',ROOT/'checks.json']
    rows=cread(files[0]);pivot=cread(files[1]);checks=jread(files[2])
    assert len(rows)==2*len(pivot)==64 and checks['history_controls']
    fig,axs=plt.subplots(1,2,figsize=(7.18,3.74),gridspec_kw=dict(width_ratios=[1.13,1.]))
    fig.subplots_adjust(left=.162,right=.982,top=.888,bottom=.243,wspace=.415)
    a,b=axs;mark(a,'a','Same launch and output readout');mark(b,'b','Changes in projected power')
    for ax in (a,b):grid(ax,'x')
    cases=[('Z1778',476,455),('Z2177',408,165),('Z2177',196,367),('O2',329,185),('O2',221,162),
           ('O2',178,391),('Z1778',312,324),('Z2177',367,196),('O2',323,197),('O2',742,738),('O6',650,678)]
    labels=[]
    for j,(tag,s,d)in enumerate(cases):
        r,=[v for v in pivot if v['board']==tag and int(v['source'])==s and int(v['receiver'])==d]
        x=float(r['source_post_db']);y=float(r['receiver_post_db'])
        labels.append(f'{tag}  {s}→{d}')
        a.plot([x,y],[j,j],c='#7d93a4',lw=1.)
        a.scatter([x],[j],s=19,marker='o',facecolor=BLUE,edgecolor='white',lw=.3,zorder=3,label='Source core'if j==0 else None)
        a.scatter([y],[j],s=24,marker='D',facecolor='none',edgecolor=RED,lw=1.,zorder=4,label='Receiver core'if j==0 else None)
    a.set(xlim=(-155.,-78.),xticks=[-150,-135,-120,-105,-90],ylim=(len(labels)-.45,-1.62),yticks=range(len(labels)),
        yticklabels=labels,xlabel='Three-mode projection with path loss (dB)')
    a.legend(loc='upper center',bbox_to_anchor=(.50,1.015),fontsize=6.3,ncol=2,handlelength=1.,columnspacing=1.2)
    group=[('Quadrature','max_quadrature_change_db',BLUE),('Aperture','max_window_change_db',INK),
           ('Basis','modal_sensitivity_db',TEAL),('Core side','own_minus_opposite_db',RED)]
    u=np.arange(len(pivot));labels=[]
    for j,(tag,name,color)in enumerate(group):
        vals=np.array([max(abs(float(v[name]))for v in rows if v['board']==r['board']and v['source']==r['source']and v['receiver']==r['receiver'])for r in pivot])
        v=np.sort(vals);labels.append(tag)
        # Each dot represents a directed row. Order within a band follows increasing absolute change.
        offset=.42*(u/float(len(u)-1)-.5)
        b.scatter(v,j+offset,c=color,s=8.4,alpha=.75,lw=.2,edgecolor='white',zorder=4)
        b.text(.02,j+.335,'max '+(f'{max(v):.2g}'if max(v)<.01 else f'{max(v):.3f}')+' dB',color=color,
            ha='left',va='center',fontsize=6.4,transform=b.get_yaxis_transform())
    b.set(xscale='log',xticks=10.**np.arange(-10,3,2),xlim=(1.e-10,230.),yticks=range(4),yticklabels=labels,
       ylim=(3.64,-.66),xlabel='Largest absolute change on either side (dB)')
    b.axvline(1.,ls='--',color=MUTE,lw=.85)
    b.text(.64,-.39,'1 dB',ha='right',va='center',fontsize=6.4,color=MUTE)
    b.text(.02,-.405,'32 directions',transform=b.get_yaxis_transform(),ha='left',va='center',color=INK,fontsize=6.45)
    fig.text(.071,.095,'The two core integrals differ by more than 1 dB in 22 of 32 directions.  All 32 meet the three numerical change tests shown.',**keyfig())
    fig.text(.071,.043,'Each dot uses the larger change of the two projections.  The physical background and complete port transfer remain unresolved.',**keyfig())
    ledger=[]
    save(fig,'B16_projection_checks','四块版图的 32 个有向近邻。左图列举 11 个方向的全部九项截面复积分，经 h28w 真实前后程读出。右图每个点对应一个方向，数值试验取两种投影中的较大改变量，分别检查相邻积分档位、截断窗、模态基底和投影侧。22 个方向的芯体积分相差超过 1 dB。没有把数值稳定性当作原生背景。',ledger,files)
    cwrite('sources.csv',manifest([*files,Path(__file__),HERE/'plot_style.py',HERE/'board_base.py']))
    jwrite('figures.json',ledger);jwrite('checks.json',dict(figures=1,outside=len(ledger[0]['label_boundary_check']),absolute_valid=False))
if __name__=='__main__':run()
