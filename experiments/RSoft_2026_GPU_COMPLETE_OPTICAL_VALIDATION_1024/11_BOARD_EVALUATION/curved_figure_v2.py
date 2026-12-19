"""Paired finite-curvature identity, all values from the numerical audit tables."""
from plot_style import *
ROOT=JOB/'curved_summary_01'
def submit(name):
    return feed(name,[(name,'curved_figure_v2.py',[],['figures.json','B15_curved_surface.pdf','B15_curved_surface.png','checks.json','sources.csv'],
       dict(lane='post',priority=9.27,ram=435,deps=['board_curved_summary_01']))])
def run():
    files=[ROOT/'summary.csv',ROOT/'controls.csv',ROOT/'history.csv',JOB/'curved_faces_F/stations.csv',JOB/'curved_faces_F/surfaces.csv']
    data=cread(files[0]);history=cread(files[2]);points=cread(files[3]);edges=cread(files[4])
    colors=[BLUE,TEAL,RED];marks=['o','s','^'];labels=[v['source']+' → '+v['receiver']for v in data]
    fig,axes=plt.subplots(2,2,figsize=(7.18,5.31))
    fig.subplots_adjust(left=.096,right=.981,bottom=.162,top=.929,wspace=.352,hspace=.54)
    a,b,c,d=axes.flat
    mark(a,'a','Real straight-to-bend contacts')
    mark(b,'b','Convergence of the flux identity')
    mark(c,'c','Effect of omitting one contribution')
    mark(d,'d','Three-mode readout at fixed launch')
    for axis in (a,b,c,d):grid(axis,'both')
    for i,r in enumerate(data):
        source=r['source'];color=colors[i];marker=marks[i]
        geom=sorted([w for w in points+edges if w['source']==source],key=lambda u:float(u['offset_um']))
        x0=[float(u['offset_um'])for u in geom];y0=[np.hypot(float(u['relative_x_um']),float(u['relative_y_um']))for u in geom]
        a.plot(x0,y0,c=color,lw=1.35,label=labels[i])
        for u in edges:
            if u['source']==source and float(u['jump_norm'])>1.e-15:
                a.scatter(float(u['offset_um']),np.hypot(float(u['relative_x_um']),float(u['relative_y_um'])),s=29,
                          marker='D',color='white',edgecolor=color,lw=1.15,zorder=4)
        h=[v for v in history if v['source']==source and v['piece']=='all']
        assert len(h)==3
        b.plot(range(3),[float(v['relative_error'])for v in h],color=color,marker=marker,ms=4.,label=labels[i])
        for j,name in enumerate(['without_face_terms','without_bulk_curvature','without_join_jump','relative_error']):
            c.scatter(float(r[name]),j+.165*(i-1),s=18,marker=marker,c=color,zorder=3)
    a.set(xlim=(-785,760),ylim=(49.15,65.9),xticks=[-700,-350,0,350,700],yticks=[50,55,60,65],
          xlabel='Offset from source anchor (µm)',ylabel='Distance to receiver axis (µm)')
    a.text(.49,.87,'◇  True curvature jump',ha='center',va='center',color=MUTE,fontsize=6.4,transform=a.transAxes)
    b.set(yscale='log',yticks=10.**np.arange(-10,-4),ylim=(1.e-10,2.5e-5),xlim=(-.17,2.17),xticks=[0,1,2],xticklabels=['C','M','F'],
         xlabel='Quadrature and aperture setting',ylabel='Relative operator residual')
    b.legend(loc='upper right',bbox_to_anchor=(.995,1.01),fontsize=6.45)
    c.set(xscale='log',xlim=(1.e-10,4.),xticks=[1.e-10,1.e-8,1.e-6,1.e-4,1.e-2,1.],ylim=(3.47,-.42),
          yticks=range(4),yticklabels=['Faces','Curvature','Join','None'],xlabel='Relative operator residual')
    names=['bulk_source','bulk_receiver','balanced_receiver']
    for j,name in enumerate(names):
        x=[float(r[name+'_pre_alpha_db'])for r in data];y=np.arange(3)+(j-1)*.185
        d.scatter(x,y,c=[INK,GOLD,TEAL][j],marker=['o','^','s'][j],s=19.,label=['Source','Receiver','Balanced'][j],zorder=3)
    d.set(xlim=(-221.,-87.),xticks=[-220,-180,-140,-100],ylim=(2.56,-1.0),yticks=range(3),yticklabels=labels,
          xlabel='Projected power before path loss (dB)')
    d.legend(loc='upper left',ncol=3,fontsize=6.05,columnspacing=.87,handlelength=1.1,
             bbox_to_anchor=(.016,1.),frameon=True,framealpha=.95,facecolor='white',edgecolor='none')
    fig.text(.092,.065,'O2   |   Cross-section flux includes both ends, all four side faces, the curvature residual and the derivative jump.',**keyfig())
    fig.text(.092,.024,'The balanced quantity includes the isolated fields at the cuts. It only checks the scalar identity on these finite slabs.',**keyfig())
    ledger=[]
    save(fig,'B15_curved_surface','O2 真实有限弯段。空心菱形标记直弧接缝。残差按最大单项矩阵谱范数归一。右下图按 h28w 前后程读取两侧芯体积分及纳入面项、曲率与导数跳项后的平衡量，未计路径损耗。平衡量包含孤立端面重叠，仅作模板自检。',ledger,files)
    cwrite('sources.csv',manifest([*files,HERE/'plot_style.py',Path(__file__),HERE/'board_base.py']))
    jwrite('figures.json',ledger);jwrite('checks.json',dict(figures=1,outside=len(ledger[0]['label_boundary_check']),absolute_valid=False))
if __name__=='__main__':run()
