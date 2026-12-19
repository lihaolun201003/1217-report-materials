"""Native terminal fields and the aperture contribution to a power mismatch."""
from phase_figures import *
def draw(rows):
    fig,axs=plt.subplots(2,2,figsize=(7.02,6.0))
    fig.subplots_adjust(left=.09,right=.936,bottom=.09,top=.944,hspace=.485,wspace=.43)
    a,b,c,d=axs.ravel()
    anchor=next(q for q in rows if q['history']=='421')
    file=R/anchor['field_array'];assert sha(file)==anchor['array_sha']
    with np.load(file) as f:
        x=f['x'];y=f['y'];u=f['native'];v=f['spectral']
    assert u.shape==v.shape==(len(y),len(x))
    assert abs(abs(np.vdot(u,v))**2-val(anchor,'complex_fidelity'))<1.e-9
    dx=float(x[1]-x[0]);top=np.max(abs(u))
    for ax,arr,label,cut in [
       (a,u,'(a)  421, native field',0),(b,v,'(b)  421, calculated field',0),
       (c,v-u,'(c)  421, residual field',-28)]:
        db=20.*np.log10(np.maximum(abs(arr)/top,1.e-12))
        n=ax.imshow(db,origin='lower',extent=[min(x)-dx/2,max(x)+dx/2,min(y)-dx/2,max(y)+dx/2],
              cmap='inferno',aspect='equal',vmin=-90,vmax=cut,interpolation='nearest',rasterized=True)
        ax.set_title(label,loc='left',pad=6,fontsize=8.7,fontweight='bold')
        ax.add_patch(mpl.patches.Rectangle((-3.5,-3.5),7,7,linewidth=.68,edgecolor='white',facecolor='none',linestyle='--'))
        ax.set(xlabel='x (µm)',ylabel='y (µm)',xticks=[-20,-10,0,10,20],yticks=[-20,-10,0,10,20])
        ax.tick_params(top=True,right=True,color='white')
        cb=fig.colorbar(n,ax=ax,fraction=.050,pad=.043)
        cb.set_ticks([-90,-75,-60,-45,-30] if cut else [-90,-75,-60,-45,-30,-15,0])
        cb.set_label('Relative field (dB)')
    annotate(d,'(d)  Window loss minus native')
    ticks=['209','421','MM','UU','O0','O1','O2']
    coords=np.arange(7)
    d.axhspan(-5,5,fc='#e7edf3',zorder=-1)
    d.axhline(0,c=INK,ls=':',lw=.75)
    for i,(field,mark,col,label) in enumerate([('original_error_db','s',C1,'All cells'),('matched_error_db','o',C0,'Matched')]):
        vals=[val(next(r for r in rows if r['history']==h),field)*1000 for h in ticks]
        d.plot(coords+.2*(i-.5),vals,ms=4.8,marker=mark,color=col,mec='white',mew=.45,ls='none',label=label)
    d.set_xticks(coords,['209','421','118\nM','118\nU','610\nO0','610\nO1','610\nO2'])
    d.set(ylabel='Window loss error (mdB)',yticks=[-10,-5,0,5],xlim=(-.52,6.52),ylim=(-12.1,6.6))
    d.tick_params(axis='x',pad=4)
    d.legend(frameon=False,ncol=2,handlelength=.8,handletextpad=.32,columnspacing=1.2,loc='upper center')
    return fig
def main():
    folder=Path.cwd();q=load(folder/'input.json')
    assert folder.is_relative_to(R/q['folder']) and q['table_sha256']==sha(folder/'source.csv')
    rows=read(folder/'source.csv');assert len(rows)==q['source_records']==7
    name=q['base'];fig=draw(rows)
    table(folder/(name+'_data.csv'),rows);export(fig,folder,name)
    save(folder/'verified.json',dict(rows=len(rows),drawing_rows=len(rows),plan=sha(folder/'input.json'),
         source_sha256=sha(folder/'source.csv'),native_table=sha(folder/(name+'_data.csv')),figure=name,script=sha(Path(__file__))))
if __name__=='__main__':main()
