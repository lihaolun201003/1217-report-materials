"""Real 3D geometry and complex modal fields. Geometry and launch data planes remain distinct."""
from plot_style import *
from angular_geometry import loadsite,FRAME,TARGET
from history_xt import table,mag
from scipy.interpolate import BarycentricInterpolator
from matplotlib.patches import Rectangle
from matplotlib.collections import LineCollection
from matplotlib.colors import ListedColormap
from fem_power import fields
import mpl_toolkits.mplot3d.art3d as art3d
def unit(x):return x/np.linalg.norm(x)
def coord(v,m):return (v-m[0])@m[1:].T
def prism(a,q,center,m,color):
    s=center+np.linspace(-94.,94.,42)
    p,x,y,t,*_=q.at(s)
    proj=coord(p,m)
    side=[]
    for u,v in [(-1,-1),(-1,1),(1,1),(1,-1)]:side.append(coord(p+3.5*(u*x+v*y),m))
    faces=[]
    for k in range(4):
        one,two=side[k],side[(k+1)%4]
        for n in range(len(s)-1):
            faces.append([one[n],one[n+1],two[n+1],two[n]])
    prim=art3d.Poly3DCollection(faces,facecolors=color,edgecolors='none',alpha=.74,linewidth=.05)
    a.add_collection3d(prim)
    for e in side:a.plot(*e.T,c=color,lw=.55)
    a.plot(*proj.T,c=color,lw=.42)
    return np.array(side)
def basis(z):
    n=401
    x=z['x_um'];A=np.r_[-40.,x,40.]
    bounds=(0,12,28,38,54,66)
    assert np.max(abs(A[list(bounds)]-[-40,-24,-3.5,3.5,24,40]))<1.e-8
    X=np.linspace(-18,18,n);W=np.zeros((n,len(A)))
    for p,q in zip(bounds,bounds[1:]):
        i=np.arange(p,q+1);j=np.flatnonzero((X>A[p])&(X<=A[q]))
        if len(j):
            V=BarycentricInterpolator(A[i],np.eye(len(i)),rng=4817)
            W[np.ix_(j,i)]=V(X[j])
    assert np.max(abs(W.sum(axis=1)-1))<1.e-9
    return X,W[:,1:-1]@(z['U']/np.sqrt(z['weights_um'])[:,None])
def image(ax,x,values,titel,i,cn):
    mark(ax,i,titel)
    dx=x[1]-x[0];ext=(x[0]-.5*dx,x[-1]+.5*dx)*2
    im=ax.imshow(dbmat(values),origin='lower',extent=ext,interpolation='nearest',cmap=cn[0],vmin=cn[1],vmax=cn[2],aspect='equal')
    ax.add_patch(Rectangle((-3.5,-3.5),7,7,linewidth=.67,fill=False,ec='white',ls='--'))
    ax.set(xlim=(-17,17),ylim=(-17,17),xticks=[-15,0,15],yticks=[-15,0,15],
           xlabel='Transported x (µm)',ylabel='Transported y (µm)')
    return im
def real_741(ledger,files):
    state=JOB/'states28/states.npz';info=JOB/'states28/incident.csv'
    sources=[FRAME/'sites.json',TARGET/'routes_analytic.json',state,info]
    files.extend(sources)
    st=table(state);X,b=basis(st);events=jread(FRAME/'sites.json');routes=jread(TARGET/'routes_analytic.json')
    f=plt.figure(figsize=(7.15,5.99))
    store={};rows=[]
    for k,tag in enumerate(('Z1778','O2')):
        e,=[r for r in events if r['board']==tag and r['source']==741]
        a,c=loadsite(e,routes);s=e['source_s_um'];t=e['receiver_s_um']
        P,x,y,w,*_=a.at(np.array([s]));R,u,v,r,*_=c.at(np.array([t]))
        e1=unit(w[0]);e3=unit(R[0]-P[0]);e3=unit(e3-e1*np.dot(e1,e3));e2=unit(np.cross(e3,e1))
        M=np.array([P[0],e1,e2,e3]);store[tag+'_local_axes_um']=M
        x0=.01+.47*k
        ax=f.add_axes([x0,.53,.471,.41],projection='3d',computed_zorder=False)
        ax.set_proj_type('ortho')
        ax.set_box_aspect([198,103,74],zoom=1.20)
        ax.set(xlim=(-100,100),ylim=(-50,50),zlim=(-7,67),xticks=[-80,0,80],yticks=[-35,0,35],zticks=[0,50])
        ax.view_init(elev=22,azim=-73)
        for v0 in [ax.xaxis,ax.yaxis,ax.zaxis]:
            v0.set_pane_color((.96,.975,.98,.8))
            v0._axinfo['grid'].update(linewidth=.35,color='#b9c7ce')
        ax.tick_params(axis='both',labelsize=5.8,pad=-3.)
        ax.set_xlabel('Longitudinal (µm)',labelpad=-4.4,fontsize=6.6)
        ax.set_ylabel('u (µm)',labelpad=-6.,fontsize=6.5)
        ax.set_zlabel('v (µm)',labelpad=-8.0,fontsize=6.5)
        store[tag+'_source_prism_um']=prism(ax,a,s,M,BLUE)
        store[tag+'_receiver_prism_um']=prism(ax,c,t,M,RED)
        rp=coord(R,M)[0]
        ax.plot([0,rp[0]],[0,rp[1]],[0,rp[2]],ls=(0,(2,1)),lw=.9,c=INK,zorder=7)
        f.text(x0+.052,.94,'('+('ab'[k])+')  '+tag+'    741 → 713',fontweight='bold',color=INK,fontsize=8.3)
        f.text(x0+.052,.906,f"Gap {e['nearest_um']:.3f} µm     Angle {e['angle_deg']:.2f}°",color=MUTE,fontsize=7.)
        f.text(x0+.052,.537,'741 launched',color=BLUE,fontsize=7,fontweight='bold')
        f.text(x0+.308,.537,'713 passive',color=RED,fontsize=7,fontweight='bold')
        row,=[q for q in cread(info) if q['board']==tag and q['source']=='741' and q['receiver']=='713' and q['level']=='h28w']
        i=int(row['input_index']);coeff=st['incident'][i,1];u=st['input_state'][i,1]
        higher=coeff[1:]@st['mode_vectors'][1:]
        allwave=b@u.reshape(28,28)@b.T
        odd=b@higher.reshape(28,28)@b.T
        for label,vv in [('full',allwave),('odd',odd)]:store[tag+'_'+label]=vv
        store[tag+'_x_um']=X
        rows.append(dict(board=tag,source=741,receiver=713,station_mm=s/1000.,
                    min_gap_um=e['nearest_um'],angle_deg=e['angle_deg'],odd_fraction=row['odd_fraction'],
                    window_power=mag(u),guided_power=mag(coeff),source_only=True))
        ax1=f.add_axes([x0+.064,.155,.17,.23])
        ax2=f.add_axes([x0+.279,.155,.17,.23])
        cmap=plt.colormaps['magma']
        glob=['ce','df']
        im1=image(ax1,X,abs(allwave)**2,'All scalar',glob[0][k],(cmap,-68,-12))
        im2=image(ax2,X,abs(odd)**2,'Odd modes',glob[1][k],(cmap,-68,-12))
        ax2.set_ylabel('')
        f.text(x0+.064,.44,f"{tag}    Higher-mode share {100*float(row['odd_fraction']):.4f}%",fontsize=7.2,color=INK)
    cax=f.add_axes([.267,.063,.466,.017])
    cb=f.colorbar(im1,cax=cax,orientation='horizontal',extend='both',ticks=[-65,-55,-45,-35,-25,-15])
    cb.set_label('Scalar intensity relative to unit launch (dB per µm²)',labelpad=2.)
    np.savez_compressed('B5_field_data.npz',**store);cwrite('B5_points.csv',rows)
    save(f,'B5_741_spatial','741→713 两版有向近邻。上方以源切线和最短连线定义局部正交坐标，画出真实 7 µm 方芯截面。下方由 h28w 隔离源路复场重建，分别显示总场与 X/Y 奇模的相干和，两者均归一到源端单位功率。未将被动导路的绝对响应着色。',ledger,sources)
def actual_vector(ledger,files):
    mode='oh_MW';raw=JOB/mode;post=JOB/('apply_'+mode)
    source=[raw/'task.json',raw/'design.ind',raw/'out.nef',post/'operators.npz',post/'hybrid.csv',post/'diagnostics.csv',post/'sources.csv']
    files.extend(source)
    meta=jread(raw/'meta.json');A=table(post/'operators.npz');n=np.loadtxt(raw/'out.nef')
    x,y,E,H,info=fields(raw,n[:,1],np.arange(4,12))
    e,=[w for w in cread(post/'hybrid.csv') if w['source']=='387' and w['level']=='h28w']
    inp=A[e['operator_key']+'_incident'][1:]
    v=np.r_[inp,0j,0j];v/=np.linalg.norm(v)
    P,Q,T,delta,G=[A[mode+'_odd_'+k] for k in ('P','Q','T','delta','G')]
    excitation=P@v;L=float(meta['L_um'])
    assert np.linalg.norm(Q.T@excitation)<1.e-12
    dx=meta['dx_um'];dy=meta['dy_um']
    values=[];balance=[];storage=dict(x_um=x,y_um=y,source_odd_coeff=inp)
    for k,z in enumerate((0.,L)):
        wave=np.exp(1.j*delta*z)*excitation
        U=T@wave
        E0=np.tensordot(U,E,axes=(0,0))
        H0=np.tensordot(U,H,axes=(0,0))
        flux=(E0*H0.conj()).real.sum(axis=0)
        norm=float((U.conj()@G@U).real)
        assert abs(norm-flux.sum())<1.e-8
        assert abs(norm-1.)<1.e-8
        values.append((abs(E0)**2).sum(axis=0))
        storage[f'Exy_{k}']=E0;storage[f'rotatedH_{k}']=H0;storage[f'signed_flux_{k}']=flux
        balance.append(dict(z_um=z,field_flux=flux.sum(),metric_flux=norm,localized_forward_power=mag(Q.T@wave),
                scalar_tail_attached=False,nominal_output_valid=False))
    C=A[e['operator_key']+'_C']
    assert np.linalg.norm(Q.T@wave-C@v)<1.e-10
    store=values[0].max()
    f=plt.figure(figsize=(7.15,4.06));a=f.add_axes([.087,.204,.24,.68]);b=f.add_axes([.392,.204,.24,.68])
    for k,ax in enumerate((a,b)):
        mark(ax,'ab'[k],'Input odd field' if k==0 else 'After 5.75 mm')
        im=ax.pcolormesh(x,y,dbmat(values[k]/store),vmin=-80,vmax=0,cmap='magma',shading='nearest',rasterized=True)
        for sign in (-1.,1.):
            ax.add_patch(Rectangle((sign*dx/2.-3.5,sign*dy/2.-3.5),7.,7.,fill=False,lw=.68,ec='white',ls='--'))
        ax.set(xlabel='Local x (µm)',ylabel='Local y (µm)',xticks=[-15,0,15],yticks=[-30,-15,0,15,30],
              xlim=(-22.5,22.5),ylim=(-36,36),aspect='equal')
        ax.text(18.,29.,'387',ha='right',color='white',fontsize=6.9)
        ax.text(-18.,-28.,'396',ha='left',color='white',fontsize=6.9)
    cb=f.colorbar(im,cax=f.add_axes([.156,.073,.415,.021]),orientation='horizontal',extend='min',ticks=[-80,-60,-40,-20,0])
    cb.set_label('Transverse |E|² relative to launch peak (dB)',labelpad=2.)
    side=f.add_axes([.728,.214,.232,.662])
    z=np.linspace(0.,L,501)
    c=np.exp(1j*delta[:,None]*z[None,:])
    p=Q.T@(excitation[:,None]*c)
    pol2=P@np.r_[0j,0j,v[:2]];pol2=Q.T@(pol2[:,None]*c)
    pred=np.sum(abs(p)**2,axis=0);second=np.sum(abs(pol2)**2,axis=0)
    assert np.all(np.isfinite(second))
    storage.update(z_um=z,transfer_x=pred,transfer_y=second)
    mark(side,'c','To guide 396')
    grid(side);side.plot(z[1:]/1000.,dbmat(pred[1:]),c=BLUE,label='x polarized')
    side.plot(z[1:]/1000.,dbmat(second[1:]),c=RED,ls=(0,(4,1.4)),label='y polarized')
    side.set(xlim=(0,5.85),ylim=(-110,-50),xticks=[0,2,4,5.75],yticks=[-110,-100,-90,-80,-70,-60,-50],
         xlabel='Parallel distance (mm)',ylabel='Odd-mode power ratio (dB)')
    side.set_xticklabels(['0','2','4','5.75'])
    side.legend(loc='lower right',borderaxespad=.2,fontsize=6.3)
    side.text(.5,.93,'Toward input 396',ha='center',va='top',fontsize=6.5,color=INK,transform=side.transAxes)
    f.text(.697,.056,'Unit power in the odd subspace',**keyfig())
    f.text(.697,.023,'Scalar launch ratio from h28w',**keyfig())
    cwrite('B6_power_balance.csv',balance);np.savez_compressed('B6_field_data.npz',**storage)
    save(f,'B6_O2_vector_section','O2 387→396 的真实偏置双芯。FemSIM 2026 网格 0.25 µm，横向留边 28 µm。由原生八个高阶超模按功率流度量合成横截面场，取实际 h28w 奇模复比再归一至奇模子空间单位输入，前两幅采用 x 偏振。图中共向泄漏沿 396 的名义反向传播至输入端。名义输出端串扰仍未分辨。',ledger,source)
def run():
    files=[Path(__file__),HERE/'plot_style.py',HERE/'angular_geometry.py',HERE/'history_xt.py',SCRIPTS/'fem_power.py']
    ledger=[]
    real_741(ledger,files);actual_vector(ledger,files)
    cwrite('figures.csv',ledger);cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(figures=len(ledger),absolute_native=False,boundary_warnings=sum(len(x['label_boundary_check']) for x in ledger)))
if __name__=='__main__':run()
