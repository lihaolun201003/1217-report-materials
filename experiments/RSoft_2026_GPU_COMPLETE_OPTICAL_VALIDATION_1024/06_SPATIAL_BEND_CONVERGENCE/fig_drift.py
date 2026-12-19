"""Frequency-domain evidence from the matched 4.5 mm straight controls."""
from phase_figures import *
from matplotlib.ticker import LogLocator,NullFormatter
from matplotlib.colors import LogNorm
import csv
def draw(rows,d,name):
    assert len(rows)==34 and len({q['label'] for q in rows})==34
    fig=plt.figure(figsize=(7.08,6.60))
    gs=fig.add_gridspec(2,2,height_ratios=[.92,1.12],left=.107,right=.975,bottom=.119,top=.945,hspace=.58,wspace=.34)
    a,b,c,h=[fig.add_subplot(gs[i,j]) for i in range(2) for j in range(2)]
    annotate(a,'a   Fundamental loss after 4.5 mm')
    annotate(b,'b   Terminal field shape')
    colors={192:C0,224:C1,260:C2,320:C3};marks={192:'o',224:'s',260:'^',320:'D'}
    legends=[]
    for n,color in colors.items():
        z=sorted([r for r in rows if int(r['n'])==n and r['no_absorber']=='False'],key=lambda r:float(r['step_um']))
        assert len(z)>4 and len({r['pitch_um'] for r in z})==1
        x=np.asarray([float(q['step_um']) for q in z]);scale=np.asarray([float(q['critical_even_step_um']) for q in z])
        y=np.asarray([float(q['endpoint_fund_db']) for q in z]);shape=np.asarray([float(q['normalized_l2']) for q in z])
        assert all((u>=v)==(q['shell_access']=='True') for u,v,q in zip(x,scale,z))
        legends.append(Line2D([0],[0],ls='-',lw=1,c=color,marker=marks[n],ms=3.8,
                 label=f"{n} × {n}   ({float(z[0]['pitch_um']):g} µm)"))
        for ax,u,v in [(a,x,y),(b,x/scale,shape)]:
            ax.plot(u,v,c=color,lw=1.15,marker=marks[n],ms=3.5,markerfacecolor='white',markeredgewidth=.86)
    a.set_xlim(.20,1.04);a.set_xticks([.25,.4,.55,.7,.85,1.])
    a.set_ylim(1.e-7,2.2e-3);a.set_yscale('log');a.set_xlabel('Axial step (µm)');a.set_ylabel('Reference loss (dB)')
    b.set_xlim(.30,1.5);b.set_xticks([.4,.6,.8,1,1.2,1.4]);b.set_xlabel('Step / first phase-wrap threshold')
    b.set_ylabel('Normalized, phase-aligned L² error')
    b.set_ylim(2.4e-5,4.e-3);b.set_yscale('log')
    b.axvspan(1.,1.5,color='#F7EAE0',zorder=-2);b.axvline(1,c='#824119',ls=':',lw=.9)
    b.text(1.03,2.55e-5,'Wrap possible',ha='left',va='bottom',color='#87411E',fontsize=7.1)
    for ax in (a,b):
        ax.yaxis.set_major_locator(LogLocator(base=10,numticks=6));ax.yaxis.set_minor_formatter(NullFormatter())
    fig.legend(handles=legends,loc='center',bbox_to_anchor=(.531,.554),ncol=4,handlelength=1.65,
               handletextpad=.45,columnspacing=1.18,fontsize=7.2,frameon=False)
    datasets=[]
    for ax,label,title in [(c,'n192_r75','c   0.25 µm pitch, 1 µm step'),(h,'n260_r150','d   0.20 µm pitch, 0.5 µm step')]:
        q=next(r for r in rows if r['label']==label)
        file=R/q['fields'];assert sha(file)==q['archive_sha']
        with np.load(file,allow_pickle=False) as f:
            n=int(q['n']);K=np.fft.fftshift(-f['K'+str(n)]);u=f['u'+str(n)];v=f[q['label']]
        err=v-np.vdot(u,v)*u
        p=abs(np.fft.fftshift(np.fft.fft2(err,norm='ortho')))**2
        assert abs(float(p.sum())-float(q['residual_power']))<1e-11
        center=float(q['shell_center_rad_um'])
        assert abs(float(p[abs(K-center)<.02].sum())-float(q['residual_shell']))<1e-11
        axis=np.fft.fftshift(np.fft.fftfreq(n))*2
        f=d/(name+'_spectrum_'+str(n)+'.csv')
        with f.open('w',encoding='utf8',newline='') as stream:
            writer=csv.writer(stream);writer.writerow(['ky_dx_over_pi / kx_dx_over_pi',*axis])
            writer.writerows([y,*line] for y,line in zip(axis,p))
        datasets.append(dict(n=n,field=label,file=f.name,sha256=sha(f)))
        im=ax.imshow(p,origin='lower',extent=[-1.-1./n,1.-1./n,-1.-1./n,1.-1./n],
                cmap='viridis',norm=LogNorm(vmin=1.e-16,vmax=1.e-7),interpolation='nearest',rasterized=True)
        ax.contour(axis,axis,K,levels=[center],colors='white',linestyles='--',linewidths=.6,alpha=.93)
        ax.set_xlim(-1,1);ax.set_ylim(-1,1)
        ax.set_xticks([-1,-.5,0,.5,1]);ax.set_yticks([-1,-.5,0,.5,1])
        ax.set_xlabel('Normalized transverse frequency, $k_x Δx/π$')
        ax.set_ylabel('$k_y Δx/π$')
        ax.set_title(title,fontsize=8.7,loc='left',fontweight='bold',pad=6)
        ax.tick_params(top=True,right=True,color='white')
    cb=fig.colorbar(im,cax=fig.add_axes([.244,.046,.596,.015]),orientation='horizontal',ticks=10.**np.arange(-16,-6,3))
    cb.ax.tick_params(labelsize=7.2);cb.ax.minorticks_off()
    fig.text(.542,.073,'Residual power per Fourier bin     /     Dashed line marks one phase cycle',ha='center',fontsize=7.3)
    return fig,datasets
def main():
    d=Path.cwd();q=load(d/'input.json')
    assert d.parent.parent==B and q['style']=='straight_wrap' and sha(d/'source.csv')==q['table_sha256']
    name=q['base'];rows=read(d/'source.csv');fig,data=draw(rows,d,name)
    table(d/(name+'_data.csv'),rows);export(fig,d,name)
    save(d/'verified.json',dict(rows=len(rows),drawing_rows=len(rows),plan=sha(d/'input.json'),
        source_sha256=sha(d/'source.csv'),native_table=sha(d/(name+'_data.csv')),figure=name,
        spectra=data,script=sha(Path(__file__))))
if __name__=='__main__':main()
