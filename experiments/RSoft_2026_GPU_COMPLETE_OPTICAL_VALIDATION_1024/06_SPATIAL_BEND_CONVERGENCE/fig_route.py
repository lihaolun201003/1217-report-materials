"""Native propagation histories with exact physical stations. No full-wave simulation."""
from fig_native import *
def line_geometry(meta):
    # Parameterize each historical line or arc from its archived center, tangent and length.
    out=[]
    for part in meta['analytic']:
        r=part['radius_mm'];L=part['s1_mm']-part['s0_mm']
        u=np.linspace(0,L,101 if r else 2)
        t0=np.array(part['t']);p=np.array(part['p']);q=np.array(part['q'])
        if r:
            center=np.array(part['center'])
            xyz=center[None,:]+np.cos(u/r)[:,None]*(p-center)[None,:]+r*np.sin(u/r)[:,None]*t0[None,:]
        else:xyz=p[None,:]+u[:,None]*t0[None,:]
        assert np.linalg.norm(xyz[-1]-q)<1e-9
        out.extend(dict(segment=part['i'],station_mm=part['s0_mm']+s,x_mm=x,y_mm=y,height_um=1000*z)
            for s,(x,y,z) in zip(u,xyz))
    return out
def native118():
    key='Fig_P6_118_history';dh=B/'historical_phase'
    plan=load(B/'jobs/whole_Z1778_118_M/case.json');meta=plan['details']
    geom=line_geometry(meta);table(D7/(key+'_centerline.csv'),geom)
    proof=load(dh/'verified.json')
    assert proof['sections']==sha(dh/'sections.csv') and proof['tail']==sha(dh/'tail118.csv')
    raw={};st={}
    for q in read(dh/'overview.csv'):
        if q['route_id']!='118' or q['board']!='Z1778':continue
        path=Path(q['source'])/'out.mon';assert sha(path)==q['monitor_sha256']
        raw[q['tier']]=readmon(path)
        st[q['tier']]=q['monitor_sha256']
    assert set(raw)==set('MU')
    m,u=raw['M'],raw['U'][::2]
    assert np.array_equal(m[:,0],u[:,0])
    x=(m[:,0]-100)*.001
    sections=[q for q in read(dh/'sections.csv') if q['route_id']=='118' and q['board']=='Z1778']
    sub={(int(q['segment']),q['tier']):q for q in sections}
    fig,axs=plt.subplots(2,2,figsize=(7.1,5.16))
    fig.subplots_adjust(left=.098,right=.973,top=.93,bottom=.105,hspace=.47,wspace=.31)
    a,b,c,d=axs.ravel()
    annotate(a,'(a)  Z1778 route 118')
    annotate(b,'(b)  Relative phase difference, U minus M')
    annotate(c,'(c)  Y-odd power in the final lift')
    annotate(d,'(d)  Fundamental power in the final lift')
    a.plot([q['station_mm'] for q in geom],[q['height_um'] for q in geom],color=INK,lw=1.6)
    a.set(xlabel='Arc length (mm)',ylabel='Board height (µm)',xticks=range(0,151,30),
          yticks=[-175,-125,-75,-25,25],xlim=(-2,152),ylim=(-210,57))
    steps=meta['analytic'];edge=steps[6]['s0_mm'];tip=steps[7]['s1_mm']
    for j in [3,5]:
        s0,s1=steps[j]['s0_mm'],steps[j]['s1_mm']
        level=-41 if j==3 else -122
        a.annotate('',xy=(s1,level),xytext=(s0,level),arrowprops=dict(arrowstyle='<->',color=C0,lw=.8,shrinkA=0,shrinkB=0))
        a.text((s0+s1)/2,level+9,f'{s1-s0:.2f} mm',ha='center',fontsize=7,color=C0)
    a.axvspan(edge,tip,color='#F4DCCA',lw=0,zorder=-1)
    a.annotate('Final lift',xy=((edge+tip)*.5,-42),xytext=(95,-8),fontsize=7.3,color=C1,
       arrowprops=dict(arrowstyle='->',color=C1,lw=.8))
    drift=[];measured=[]
    for j in (3,5):
        left,right=steps[j]['s0_mm'],steps[j]['s1_mm']
        select=(x>=left)&(x<=right)
        assert min(u[select,4].min(),m[select,4].min())>1e-5
        # M and U sampled at the same physical positions. Phase is the odd mode relative to the fundamental.
        dphi=np.rad2deg(np.unwrap(np.deg2rad((u[select,7]-u[select,5])-(m[select,7]-m[select,5]))))
        dphi=dphi-360*round(dphi[0]/360)
        y=x[select];di=np.unique(np.r_[0,np.arange(0,len(y),20),len(y)-1])
        drift.extend(dict(segment=j,station_mm=y[i],delta_phase_deg=dphi[i]) for i in di)
        angle=val(sub[j,'U'],'oddY_advance_deg')-val(sub[j,'M'],'oddY_advance_deg')
        measured.append(dict(segment=j,entry_deg=dphi[0],exit_deg=dphi[-1],observed_advance_difference_deg=dphi[-1]-dphi[0],
             fitted_advance_difference_deg=angle,start_mm=y[0],end_mm=y[-1],U_source=st['U'],M_source=st['M']))
        b.plot(y[di],dphi[di],color=C0 if j==3 else C2,lw=1.25)
        b.plot([y[0],y[-1]],[dphi[0],dphi[-1]],'o',color=C0 if j==3 else C2,ms=3)
        jx=(17,-33) if j==3 else (102,-41)
        b.text(*jx,f'{angle:.2f}°'.replace('-','−'),fontsize=7.7,color=C0 if j==3 else C2)
    b.axvline(steps[4]['s0_mm'],color='#8490A0',lw=.75,ls=':',zorder=0)
    b.text(45,1,'62.1 µm arc',fontsize=7,va='top',color=INK)
    b.set(xlabel='Arc length (mm)',ylabel='Phase difference (deg)',xlim=(0,152),xticks=range(0,151,30),ylim=(-82,7))
    table(D7/(key+'_phase.csv'),drift);table(D7/(key+'_advances.csv'),measured)
    tail=read(dh/'tail118.csv')
    for ax,sc,yl,lim in [(c,'oddY','Y-odd power (%)',None),(d,'fundamental','Fundamental power (%)',None)]:
        for diag in (0,steps[7]['s0_mm']-edge,tip-edge):ax.axvline(diag,lw=.75,c='#8490A0',ls=':',zorder=0)
        for t,col,style in [('M',C1,'--'),('U',C0,'-')]:
            xx=np.array([float(q['relative_to_bend_um'])*.001 for q in tail if q['grid']==t])
            v=np.array([float(q[sc])*100 for q in tail if q['grid']==t])
            ax.plot(xx,v,color=col,ls=style,label='Grid '+t,lw=1.05)
        ax.set(xlabel='Distance from final lift entrance (mm)',ylabel=yl,xlim=(-.14,3.94),xticks=np.arange(0,4,.5))
        lo,hi=ax.get_ylim()
        ax.set_ylim(lo,hi+.19*(hi-lo))
        ax.legend(frameon=False,loc='upper center',ncol=2,handlelength=2.2,columnspacing=1.15,borderaxespad=.27)
    save(D7/(key+'_sources.json'),dict(grid='RSoft BeamPROP 2020.03 M and U',raw_monitor_sha256=st,
        geometry_sha256=meta['route_sha256'],tail=(dh/'tail118.csv').relative_to(R).as_posix(),tail_sha256=proof['tail'],
        station='Physical centerline length excludes 100 um entry section. Final-lift traces include original terminal lead.',
        panel_b='Raw signed phase differences at identical axial positions sampled every 20 um. Labels are fitted advances.'))
    export(fig,D7,key)
if __name__=='__main__':native118()
