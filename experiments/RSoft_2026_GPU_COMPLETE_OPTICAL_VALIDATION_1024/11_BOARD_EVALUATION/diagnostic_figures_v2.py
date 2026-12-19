"""Finite slab and residual diagnostics with source-data manifests."""
from plot_style import *
from matplotlib.patches import Rectangle
from matplotlib.ticker import MultipleLocator
def job(tag):
    outputs=[n+ext for n in ('B13_finite_slabs','B14_launch_residual')for ext in ('.pdf','.png','.preview.png')]
    return feed(tag,[(tag,'diagnostic_figures_v2.py',[],['figures.json','checks.json','sources.csv',*outputs],
        dict(lane='post',priority=9.29,ram=455,deps=['board_faces_F','board_free530_M','board_mixed_synthesis_01']))])
def slabs(ledger):
    path=JOB/'bare_angles';coeff=path/'straight.csv';points=path/'coordinates.csv'
    balanced=JOB/'faces_F/balance.csv';direct=JOB/'real_slab_F/results.csv'
    rows=cread(balanced);assert len(rows)==6
    p=next(x for x in cread(coeff)if x['source']=='221')
    xyz=[x for x in cread(points)if x['source']=='221']
    a0=-float(p['source_straight_before_um']);b0=float(p['receiver_straight_after_um'])
    yaw=float(p['signed_receiver_in_source_deg']);c=np.cos(np.radians(yaw));s=np.sin(np.radians(yaw))
    fig=plt.figure(figsize=(7.16,3.84))
    a=fig.add_axes([.092,.231,.333,.600]);b=fig.add_axes([.624,.231,.348,.600])
    mark(a,'a','O2   ·   221 → 162   ·   projected axes')
    mark(b,'b','Readout before material loss')
    h=np.linspace(-35,35,100)
    a.fill_betweenx(h,a0,(b0-s*h)/c,color=LIGHT,alpha=1,zorder=-2)
    a.axvline(a0,c=MUTE,lw=.76,ls='--');a.plot((b0-s*h)/c,h,c=MUTE,lw=.76,ls='--')
    for name,color in [('source',BLUE),('receiver',GOLD)]:
        part=[r for r in xyz if r['route']==name]
        x=[float(r['in_source_long_um'])for r in part];y=[float(r['in_source_x_um'])for r in part]
        a.plot(x,y,lw=1.6,c=color,solid_capstyle='round')
    a.scatter([a0],[0],s=22,c=BLUE,zorder=4)
    a.scatter([b0*c],[b0*s],s=22,c=GOLD,zorder=4)
    a.scatter([0],[0],s=29,fc='white',ec=INK,lw=.9,zorder=4)
    a.text(a0-17.,4.6,'221',ha='right',va='center',color=BLUE,weight='bold',fontsize=6.9)
    a.text(b0*c+19.,b0*s-3.4,'162',color='#b35810',ha='left',va='center',weight='bold',fontsize=6.9)
    a.text(-5.,27.8,'Common slab',ha='center',va='center',color=INK,fontsize=7.15,weight='bold')
    a.text(-5.,22.2,'ΔY = '+fmt(float(p['dy_um']),0)+' µm',ha='center',va='center',color=INK,fontsize=6.72)
    a.text(75.,-11.,f'{yaw:.3f}° yaw',color=INK,fontsize=6.85,ha='center')
    a.text(-186.,-28.7,'−342 µm',ha='center',color=MUTE,fontsize=6.42)
    a.text(198.,-28.7,'+349 µm',ha='center',color=MUTE,fontsize=6.42)
    a.set(xlim=(-570,570),ylim=(-35,35),xticks=[-500,-250,0,250,500],yticks=[-30,-15,0,15,30],
         xlabel='Source axis coordinate (µm)',ylabel='Source-frame X (µm)')
    grid(b,'x')
    order=['742','738','221','162','578','650'];lookup={r['source']:r for r in rows}
    yt=np.arange(len(order));b.axhspan(1.5,3.5,fc='#fcf0ee',zorder=-1,lw=0)
    for y,src in enumerate(order):
        row=lookup[src]
        vals=[float(row[q+'_port_pre_alpha_db'])for q in ('bulk_source','bulk_receiver','adjusted_receiver','adjusted_source')]
        assert abs(vals[2]-vals[3])<1.e-5
        b.plot([vals[0],vals[1]],[y-.15,y+.15],c='#a3b3bf',lw=.8,zorder=2)
        for val,off,col,marker in zip(vals[:3],[-.15,.15,0],[BLUE,GOLD,TEAL],['o','s','D']):
            b.scatter([val],[y+off],c=col,edgecolor='white',marker=marker,s=17.5,lw=.37,zorder=4)
        xtext=min(vals[:3])-7.
        if src=='162':xtext=-146.
        if src=='221':xtext=-127.
        if src in ('221','162'):
            diff=abs(vals[0]-vals[1])
            b.text(xtext,y-.21,f'{diff:.1f} dB',ha='right',va='center',color=RED,fontsize=6.58,
                bbox=dict(fc='#fcf0ee',ec='none',pad=.25))
    b.set(xlim=(-223,-85),ylim=(len(order)-.48,-.52),xticks=[-210,-180,-150,-120,-90],
         yticks=yt,yticklabels=[x+' → '+lookup[x]['receiver']for x in order],xlabel='Three-mode projection (dB)')
    b.tick_params(axis='y',length=0,pad=3.);b.spines['left'].set_visible(False)
    leg=[Line2D([],[],marker=m,ms=4.1,c=color,lw=0,label=q)for m,color,q in [('o',BLUE,'Source'),('s',GOLD,'Receiver'),('D',TEAL,'With faces')]]
    b.legend(handles=leg,loc='upper center',bbox_to_anchor=(.47,1.21),ncol=3,fontsize=6.32,columnspacing=.95,handlelength=.93)
    fig.text(.092,.069,'Each core integral uses the same intersection of two straight slabs.  The transverse scale in (a) is expanded.',**keyfig())
    fig.text(.092,.025,'Adding isolated-mode flux at the clipped faces closes the identity.  The combined overlap includes field tails at those faces.',**keyfig())
    sources=[coeff,points,balanced,direct,JOB/'faces_F/boundaries.csv']
    save(fig,'B13_finite_slabs','O2 共法向处 221→162 相对高差 −50 µm。左图只在源坐标中展开水平投影，两个点为相邻的直段起止。右图保留同一几何交域的两侧体积分。加入相应的有限端面通量后，两个值重合。162→221 的原始两侧相差 106 dB，闭合值仍包含孤立尾场，不能用作端口串扰。',ledger,sources)
    return sources
def fields(ledger):
    d=JOB/'free530_M';a0=d/'fields.npz';p0=d/'stations.csv';p1=d/'endpoints.csv';p2=JOB/'mix530_M_summary/traces.npz'
    rows=[r for r in cread(p0)if r['input']=='mixed'and r['basis']=='SEM'];assert len(rows)==23
    q=next(r for r in cread(p1)if r['input']=='mixed'and r['basis']=='SEM')
    with np.load(a0,allow_pickle=False)as z:
        E=z['mixed_SEM_residual'];raw=E+z['mixed_SEM_guided'];x=z['x_um'];y=z['y_um']
    with np.load(p2,allow_pickle=False)as z:
        st=z['z_um']*.001;power=np.sum(z['blank_received'],axis=1)
    image=dbmat(abs(E)**2/np.max(abs(raw)**2))
    assert abs(np.sum(abs(E)**2)/np.sum(abs(raw)**2)-float(q['residual_fraction']))<1.e-12
    fig=plt.figure(figsize=(7.16,3.86))
    a=fig.add_axes([.088,.229,.329,.616]);b=fig.add_axes([.619,.233,.342,.600])
    a.set_title('(a)  530 → 666   ·   residual at entry',loc='left',fontweight='bold',color=INK,y=1.035)
    mark(b,'b','Matched blank   ·   M grid')
    edge=.5*(x[1]-x[0]);ext=(x[0]-edge,x[-1]+edge,y[0]-edge,y[-1]+edge)
    q0=a.imshow(image,origin='lower',extent=ext,cmap='magma',vmin=-112,vmax=-40,aspect='equal',interpolation='none',rasterized=True)
    a.add_patch(Rectangle((-3.5,-3.5),7.,7.,fill=False,ec='white',lw=.8))
    a.set(xlabel='X (µm)',ylabel='Y (µm)',xticks=[-80,-60,-40,-20,0,20],yticks=[-20,0,20,40,60])
    h=a.get_position()
    cax=fig.add_axes([h.x1+.012,h.y0+.041,.0115,h.height-.077])
    cbar=fig.colorbar(q0,cax=cax,extend='both',ticks=[-110,-90,-70,-50]);cbar.ax.tick_params(labelsize=6.24,pad=2.)
    cbar.ax.set_title('dB',loc='center',fontsize=6.3,pad=5)
    grid(b,'both')
    b.plot(st,dbmat(power),c=INK,lw=1.25,zorder=4,label='Native')
    distance=np.array([float(x0['z_um'])*.001 for x0 in rows])
    for key,color,style,line,label in [('uniform_residual_db',RED,'o','-','Residual'),('edge_tapered_db',GOLD,'','--','Tapered'),
           ('guided_tail_db',TEAL,'s',':','Three modes')]:
        values=[float(row[key])for row in rows]
        b.plot(distance,values,color=color,marker=style,markevery=2,ms=2.4,ls=line,lw=.95 if color!=TEAL else 1.15,label=label)
    for name,u,v,co in [('actual_blank_db',5.86,-79.8,INK),('guided_tail_db',5.5,-125.,TEAL)]:
        b.text(u,v,fmt(float(q[name]),1)+' dB',va='center',ha='right',color=co,fontsize=6.5,bbox=dict(fc='white',ec='none',pad=.3))
    b.set(xlim=(.35,6.08),ylim=(-130,-60),yticks=[-120,-100,-80,-60],xticks=[1,2,3,4,5,6],
          xlabel='Distance from local entry (mm)',ylabel='Receiver projection (dB)')
    b.legend(loc='lower left',bbox_to_anchor=(.012,.527),ncol=2,fontsize=6.15,columnspacing=.70,handlelength=1.35,
             frameon=True,facecolor='white',edgecolor='none',borderpad=.34,framealpha=.94)
    fig.text(.088,.069,'The entry residual carries '+fmt(100.*float(q['residual_fraction']),4)+'% of the aperture power.  The color scale uses the incident peak.  White marks the core.',**keyfig())
    fig.text(.088,.025,'The residual propagates in homogeneous cladding here.  The native blank retains the source guide and the simulation boundaries.',**keyfig())
    sources=[a0,p0,p1,p2,d/'diagnoses.csv',d/'checks.json']
    save(fig,'B14_launch_residual','Z1778 530→666 的真实 M 前程。入口复场在标量谱元三导模上的正交余量，以原始入射峰值强度为分母。右图将余量置于均匀包层传播，并显示入口边缘 8 µm 加窗的对照。原生空白保留源芯。余量含模态截断、窗及数值差异，不能直接解释为弯曲辐射。',ledger,sources)
    return sources
if __name__=='__main__':
    ledger=[];paths=slabs(ledger)+fields(ledger)
    cwrite('sources.csv',manifest([Path(__file__),HERE/'plot_style.py',HERE/'board_base.py',*paths]))
    jwrite('figures.json',ledger);jwrite('checks.json',dict(figures=len(ledger),outside=sum(len(i['label_boundary_check'])for i in ledger),absolute_valid=False))
