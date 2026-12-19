"""Real receiver arc geometry, matched launch denominator and isolated suffix readout."""
from plot_style import *
ROOT=JOB/'contact476_values'
GE=JOB/'contact476_geometry'
def submit(name):
    return feed(name,[(name,'contact476_figure_v2.py',[],['checks.json','figures.json','B18_receiver_drop.pdf','B18_receiver_drop.png','sources.csv'],
        dict(lane='post',priority=9.14,ram=420,deps=['board_contact476_values']))])
def draw():
    files=[ROOT/'profiles.csv',ROOT/'checkpoints.csv',ROOT/'injection.csv',ROOT/'checks.json',GE/'joins.csv',GE/'selection.csv']
    v=cread(files[0]);by={n:[p for p in v if int(p['level'])==n]for n in (24,28,32)}
    def values(key,n=28):return np.array([float(r[key])for r in by[n]])
    z=values('z_um')*.001;event=cread(files[4]);x=np.array([float(p['z_um'])for p in event[1:-1]])*.001
    assert len(z)==4501
    fig,axs=plt.subplots(2,2,figsize=(7.18,5.18))
    fig.subplots_adjust(left=.093,right=.978,bottom=.193,top=.921,hspace=.545,wspace=.37)
    a,b,c,d=axs.ravel()
    for ax in (a,b,d):
        ax.set_xlim(0.,4.5);ax.set_xticks([0.,1.,2.,3.,4.5])
        ax.axvspan(x[0],x[-1],color=LIGHT,zorder=-3,lw=0.)
        for w in x:ax.axvline(w,lw=.52,color=MUTE,ls=(0,(2,3)),zorder=-1)
        grid(ax,'y');ax.set_xlabel('Source station in local test (mm)')
    mark(a,'a','Receiver height on Z1778')
    a.plot(z,values('source_world_z_um'),color=INK,ls=':',lw=1.25)
    a.plot(z,values('straight_world_z_um'),color=GOLD,ls=(0,(4,2)),lw=1.15)
    a.plot(z,values('receiver_world_z_um'),color=TEAL,lw=1.4)
    a.set_ylim(15.,88.);a.set_yticks([25.,50.,75.]);a.set_ylabel('Layout height (µm)')
    a.text(2.92,78.,'Source 476',color=INK,fontsize=6.65)
    a.text(2.45,30.,'Receiver 455',color=TEAL,fontsize=6.65)
    a.text(.56,18.1,'Straight control',color='#995009',fontsize=6.4)
    mark(b,'b','Separation on each source plane')
    b.plot(z,values('gap_um'),color=TEAL,lw=1.42,label='Actual')
    b.plot(z,values('straight_gap_um'),color=GOLD,lw=1.12,ls=(0,(4,2)),label='Straight')
    b.set_ylim(35.,172.);b.set_yticks([50.,75.,100.,125.,150.]);b.set_ylabel('Separation (µm)')
    b.scatter([2.25],[50.],s=15,color=RED,zorder=6)
    b.annotate('50 µm',xy=(2.25,50),xytext=(2.65,41.),fontsize=6.55,color=RED,arrowprops=dict(arrowstyle='-',lw=.55,color=RED))
    b.legend(loc='upper center',ncol=2,columnspacing=1.2)
    mark(c,'c','Odd-mode share at the 476 entrance')
    idx=np.arange(3)
    Fx=np.array([values('X_power',n)[0]/values('guided_power',n)[0]for n in by])*100.
    Fy=np.array([values('Y_power',n)[0]/values('guided_power',n)[0]for n in by])*100.
    c.bar(idx,Fx,.51,color=BLUE,label='X odd')
    c.bar(idx,Fy,.51,bottom=Fx,color=TEAL,label='Y odd')
    for i,v0 in enumerate(Fx+Fy):c.text(i,v0+.019,fmt(v0,4)+'%',ha='center',fontsize=6.5,color=INK)
    c.set_xlim(-.66,2.66);c.set_ylim(0.,.89);c.set_yticks([0.,.2,.4,.6,.8]);c.set_ylabel('Fraction of guided power (%)')
    c.set_xticks(idx,labels=['h24w','h28w','h32w']);c.set_xlabel('Isolated source basis')
    c.legend(loc='upper center',ncol=2,columnspacing=1.3)
    grid(c,'y')
    mark(d,'d','Receiver 455, isolated modes')
    for key,label,color in [('suffix_F','F',INK),('suffix_X','X odd',BLUE),('suffix_Y','Y odd',TEAL)]:
        data=np.stack([values(key,j)for j in by]);traces=dbmat(data)
        d.fill_between(z,np.min(traces,axis=0),np.max(traces,axis=0),facecolor=color,lw=0.,alpha=.18)
        d.plot(z,traces[1],color=color,lw=1.27)
        d.text(3.75,traces[1,-1]+.72,label,fontsize=6.35,color=color)
    d.set_ylim(-17.,2.2);d.set_yticks([-15.,-10.,-5.,0.]);d.set_ylabel('Guided power at output (dB)')
    fig.text(.049,.055,'Shading marks the pair of vertical arcs.  The passive control extends the final straight backward.  Both use the same launch.',**keyfig())
    fig.text(.049,.024,'The isolated 476 prefix sets the input fractions.  Each curve in (d) uses one unit mode, with no material attenuation added.',**keyfig())
    ledger=[]
    save(fig,'B18_receiver_drop','Z1778 的 476→455。真实受路先降高 50 µm，随后出现一个最近点。展直对照保留受路出口位置与切向。图 c 为真实源路在 139.216 mm 处的三模功率比例，图 d 为受路各站独立注入单位模式后的孤立三模输出。图 d 细带表示三种基底的范围。各量均由标量模型给出。',ledger,files)
    cwrite('sources.csv',manifest([*files,Path(__file__),HERE/'plot_style.py',HERE/'board_base.py']))
    jwrite('figures.json',ledger);jwrite('checks.json',dict(figures=1,outside=len(ledger[0]['label_boundary_check']),absolute_valid=False))
if __name__=='__main__':draw()
