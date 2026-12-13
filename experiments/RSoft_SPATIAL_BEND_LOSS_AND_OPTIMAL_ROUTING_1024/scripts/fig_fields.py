"""Images from exported BeamPROP complex planes and native monitor samples."""
from figstyle import *
from fig_geometry import E,F,D,centers
PAIRS=[(E,'第 637 路','倾斜双圆弧 E'),(F,'第 741 路','穿弯长坡 F')]
CM=LinearSegmentedColormap.from_list('beam',['#0E223B','#124164','#147B98','#22AAA3','#8BD4B0','#F6E387','#FDFAE0'])
def read(key):
    field=np.load(ME/'native_planes'/(key+'.npz'))
    obs=np.load(ME/'beam'/'direct22'/(key+'.npz'))
    m=obs['monitor'];y=obs['ref_monitor']
    assert len(m)==m[-1,0]+1 and np.array_equal(m[:,0],y[:,0])
    assert max(abs(field['edges_um']-obs['edge_um']))<1.e-8
    return field,obs
def decibels(a,ref):
    # Clipping only outside the plotted colour range.
    return 10*np.log10(np.maximum(a/ref,1e-10))
def maps():
    fig=head(4,'原生光场','连续通过空间弯道的光场分布',
      '三维 BeamPROP    /    ADI Padé (2, 2)    /    Δx = Δy = 0.25 μm    /    Δs = 1 μm    /    沿程每 40 μm 输出复场',
      size=(12.6,7.7))
    norm=Normalize(-40,0,clip=True)
    metrics=[]
    for j,(key,rid,g) in enumerate(PAIRS):
        fields,sig=read(key);x=fields['x_um'];h=x[1]-x[0]
        pix=fields['relative_intensity_xz_yz'][:,0,:]
        assert len(x)%2==1 and abs(x[len(x)//2])<1.e-9
        base=pix[0,len(x)//2]
        s=(fields['s_um']-100)/1000;ds=s[1]-s[0]
        edges=(fields['edges_um']-100)/1000
        m=sig['monitor']
        assert np.allclose(m[::40,0],fields['s_um'])
        y=.505 if not j else .16
        ah=.204
        ax=fig.add_axes([.088,y,.578,ah]);ax.grid(False)
        ax.imshow(decibels(pix.T,base),origin='lower',extent=(s[0]-.5*ds,s[-1]+.5*ds,x[0]-.5*h,x[-1]+.5*h),
                  aspect='auto',cmap=CM,norm=norm,interpolation='nearest',rasterized=True)
        label(ax,f'{"a" if not j else "c"}    {rid}    /    {g}    /    局部 y = 0',y=1.09)
        ax.set_ylabel('局部 x  /  μm')
        ax.set_ylim(-18,18);ax.set_yticks([-15,-10,-5,0,5,10,15])
        ax.set_xlim(s[0],s[-1]);ax.set_xticks(np.arange(0,s[-1],5))
        if j:ax.set_xlabel('沿程弧长  /  mm',labelpad=4.6)
        for t in edges[1:-1]:
            ax.axvline(t,ls=(0,(3,4)),color='white',alpha=.73,lw=.77)
        a=fig.add_axes([.719,y,.139,ah]);a.grid(False)
        img=a.imshow(decibels(abs(sig['final'])**2,base),origin='lower',
            extent=(x[0]-h/2,x[-1]+h/2,x[0]-h/2,x[-1]+h/2),interpolation='nearest',norm=norm,cmap=CM)
        a.set_xlim(-12,12);a.set_ylim(-12,12);a.set_xticks([-10,0,10]);a.set_yticks([-10,0,10])
        a.add_patch(Rectangle((-3.5,-3.5),7,7,edgecolor='white',lw=.95,linestyle='--',facecolor='none'))
        label(a,('b' if not j else 'd')+'    出口截面',y=1.09)
        if j:a.set_xlabel('x  /  μm',labelpad=4.6)
        a.set_ylabel('y  /  μm',labelpad=1)
        for ix,t in enumerate(s):
            q=fields['integrated_x_y'][ix]
            metrics.append(dict(id=key,s_mm=t,centroid_x_um=(q[0]@x)/q[0].sum(),centroid_y_um=(q[1]@x)/q[1].sum(),
                   peak_relative_db=decibels(pix[ix].max(),base),window_integral=q[0].sum()*h))
    cb=fig.colorbar(img,cax=fig.add_axes([.896,.16,.013,.549]),ticks=[-40,-30,-20,-10,0])
    cb.set_label('相对入射峰值的光强  /  dB',labelpad=7)
    save(fig,'04_native_field','局部横截面沿中心线平行移动。纵剖面虚线标出几何接头，出口图虚框为 7 × 7 μm 芯区。色标下限为 −40 dB。',metrics)
def powers():
    fig=head(5,'模式转换','基模功率与三导模总功率沿程分离',
           '两次独立的连续传播计算，均以对应入口功率归一化。浅色区域为水平转弯段，端部各含 100 μm 匹配直段。',size=(12.6,7.4))
    metrics=[]
    for j,(key,rid,g) in enumerate(PAIRS):
        field,sig=read(key);m=sig['monitor'];x=(m[:,0]-100)/1000
        op=m[:,[1,3,4]].sum(1)
        pos=.088+.466*j
        for i,y in enumerate([.482,.17]):
            ax=fig.add_axes([pos,y,.394,.224]);ax.grid(axis='x',visible=False)
            for el in centers[key]['analytic']:
                if el['kind'] in ('inclined_arc','tilted_arc'):
                    ax.axvspan(el['s0_mm'],el['s1_mm'],fc=TEAL,alpha=.067,lw=0)
            if not i:
                label(ax,('a' if not j else 'b')+f'    {rid}    /    {g}',y=1.079)
                for val,c,l,ls in [(m[:,1],BLUE,'基模','-'),(op,TEAL,'三导模合计','-'),(m[:,2],INK,'窗口功率','--')]:
                    ax.plot(x,100*val,c=c,lw=.99 if l!='窗口功率' else 1.05,label=l,ls=ls,rasterized=True)
                if not j:ax.set_ylabel('功率占比  /  %')
                ax.tick_params(labelbottom=False)
                ax.set_ylim((98.3,100.09) if not j else (95,100.24))
                if not j:ax.legend(loc='lower left',ncol=1,fontsize=9.6,handlelength=2.1)
            else:
                for val,c,l in [(m[:,3],ORANGE,'x 向奇模'),(m[:,4],PURPLE,'y 向奇模')]:
                    ax.plot(x,100*val,c=c,lw=.91,label=l,rasterized=True)
                if not j:ax.set_ylabel('奇模功率占比  /  %')
                ax.set_xlabel('沿程弧长  /  mm',labelpad=5)
                ax.set_ylim((-.07,1.52) if not j else (-.13,3.05))
                if not j:ax.legend(loc='upper left')
            ax.set_xticks(np.arange(0,x[-1],5));ax.set_xlim(x[0],x[-1])
        metrics.append(dict(id=key,n=len(x),step_um=1,peak_px=m[:,3].max(),peak_py=m[:,4].max(),
            peak_odd=(m[:,3]+m[:,4]).max(),end_px=m[-1,3],end_py=m[-1,4],end_p0=m[-1,1],end_guided=op[-1],end_window=m[-1,2]))
    save(fig,'05_mode_power','三导模指直波导基模与两支正交奇模的标量投影。弯段投影随局部场型变化，窗口内未投影功率仍可能回耦。两列纵轴尺度不同。',metrics)
if __name__=='__main__':maps();powers()

