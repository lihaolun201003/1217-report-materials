"""Complex-field evidence for true native prefix, local receiver and matched blank."""
from plot_style import *
from postbeam import read_field
from matplotlib.patches import Rectangle
from matplotlib.ticker import FixedLocator
def native(index,ref):
    paths=[ref/'profiles.npz',ref/'observations.csv',JOB/'mix530_M_src/meta.json',JOB/'projection530_M/powers.csv']
    obs={r['tier']:r for r in cread(paths[1]) if r['source']=='530' and r['tier']in ('C','M')}
    meta=jread(paths[2]);base=cread(paths[3]);power={r['side']:r for r in base}
    assert meta['board']=='Z1778' and meta['source']==530 and meta['receiver']==666
    q=np.array(meta['real_geometry']['points']);fig=plt.figure(figsize=(7.16,4.98))
    a0=None;same=None;common=None;rows=[]
    for k,(role,label)in enumerate([('src','Actual entry'),('live','Two cores at exit'),('blank','Blank at exit')]):
        f=JOB/f'mix530_M_{role}/out.fld';paths.extend([f,f.parent/'task.json'])
        x,y,E,z=read_field(f)
        h=np.diff(x)[0];assert max(abs(np.diff(y)-h))<1.e-10 and abs(h-.25)<1.e-12
        if k==0:same=(x,y);common=float(np.max(abs(E)**2))
        assert np.array_equal(same[0],x)and np.array_equal(same[1],y)
        density=abs(E)**2
        check=float(power['live']['raw_prefix_window']if k==0 else power[role]['branch_raw_end_power'])
        assert abs(density.sum()*h*h-check)<1.e-8
        dx,dy=q[0 if k==0 else 1,:2]
        rows.append(dict(role=role,field_sha=sha(f),x_um=dx,y_um=dy,raw_power=check,normalizing_peak=common,
          common_image_min_db=-100.,z_file_um=z,length_um=q[-1,2],x_side=h,shifted=False))
        a=fig.add_axes([.078+k*.297,.543,.25,.358])
        img=a.imshow(dbmat(density/common),origin='lower',cmap='magma',interpolation='nearest',rasterized=True,
            extent=(x[0]-h/2.,x[-1]+h/2.,y[0]-h/2.,y[-1]+h/2.),vmin=-100.,vmax=0.,aspect='equal')
        a.add_patch(Rectangle((-3.5,-3.5),7.,7.,ec='white',fc='none',lw=.72))
        a.add_patch(Rectangle((dx-3.5,dy-3.5),7.,7.,ec='#51f0e0',fc='none',lw=.98,ls='-'if k==1 else '--'))
        a.set(xticks=[-80,-60,-40,-20,0,20],yticks=[-20,0,20,40,60],xlabel='X (µm)')
        if k==0:a.set_ylabel('Y (µm)')
        else:a.tick_params(labelleft=False)
        a.tick_params(labelsize=6.25,pad=2.)
        mark(a,'abc'[k],label)
    leg=fig.add_axes([.936,.58,.01,.28]);cb=fig.colorbar(img,cax=leg,ticks=[-100,-75,-50,-25,0],extend='min')
    cb.outline.set_linewidth(.45);leg.yaxis.set_ticks_position('right');leg.tick_params(labelsize=5.85,length=1.7,pad=1.9)
    fig.text(.952,.88,'dB',color=INK,fontsize=6.35,ha='center')
    fig.text(.078,.965,'Z1778   ·   530 → 666      |      M grid   ·   intensity relative to the peak of the incident field',color=INK,fontsize=7.5,fontweight='bold')
    b=fig.add_axes([.091,.151,.397,.237]);c=fig.add_axes([.607,.151,.355,.237])
    mark(b,'d','Receiver-mode projection')
    mark(c,'e','Local margin above background')
    with np.load(paths[0],allow_pickle=False)as z:
        for tier,color,ls in [('C',BLUE,'--'),('M',TEAL,'-')]:
            key='n530_'+tier+'_';dist=z[key+'z_um']/1000.
            live=dbmat(np.sum(abs(z[key+'active'])**2,axis=1));blank=dbmat(np.sum(abs(z[key+'blank'])**2,axis=1))
            margin=z[key+'margin_db'];row=obs[tier]
            assert abs(live[-1]-float(row['active_db']))<1.e-7 and abs(blank[-1]-float(row['blank_db']))<1.e-7
            assert abs(margin[-1]-float(row['local_margin_db']))<1.e-7
            b.plot(dist,live,ls=ls,c=color,lw=1.15,label=tier+' active')
            b.plot(dist,blank,ls=ls,c=(GOLD if tier=='C'else RED),lw=1.,label=tier+' blank')
            c.plot(dist,margin,ls=ls,c=color,lw=1.1,label=tier)
    b.set(ylim=(-99.,-60.),yticks=[-95,-85,-75,-65],ylabel='Power ratio (dB)')
    c.axhline(10.,lw=.84,c=RED,ls=':')
    c.text(5.8,11.4,'10 dB screen',color=RED,ha='right',fontsize=6.25)
    c.set(ylim=(-29.,16.),yticks=[-20,-10,0,10],ylabel='Margin (dB)')
    for a in [b,c]:
        a.set(xlim=(0.,6.),xticks=range(7),xlabel='Distance along section (mm)');grid(a)
    h,n=b.get_legend_handles_labels()
    fig.legend(h,n,loc='upper center',bbox_to_anchor=(.527,.465),ncol=4,columnspacing=1.35,fontsize=6.7)
    fig.text(.079,.048,'White squares mark the source.  Cyan squares mark the receiver (solid) or the matching sampling window (dashed).',**keyfig())
    fig.text(.079,.015,'The paired runs use the same input field.  The margin uses the greater of the local blank and the active peak-to-peak range.',**keyfig())
    cwrite('field_checks.csv',rows)
    save(fig,'B11_native_mixed_field','Z1778 的 530→666。上排为 BeamPROP 原生复场强度，均以入射面峰值归一化。颜色显示至 −100 dB，方形表示源芯及接收芯或对应空白投影区。下排为真实前程原场在双芯和空白分支的三导模读数及 ±25 µm 局部裕量。两网格均未通过背景判据。图中强度与导模接收功率使用不同物理定义。',index,paths)
    return paths
if __name__=='__main__':
    ledger=[];p=native(ledger,JOB/sys.argv[1])
    cwrite('sources.csv',manifest([Path(__file__),HERE/'plot_style.py',HERE/'board_base.py',SCRIPTS/'postbeam.py',*p]))
    jwrite('figures.json',ledger);jwrite('checks.json',dict(figures=len(ledger),outside=sum(len(i['label_boundary_check'])for i in ledger),absolute_valid=False))
