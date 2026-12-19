"""Separate model comparisons and measured interventions, using immutable input snapshots."""
from phase_figures import *
def optical(data):
    fig,axs=plt.subplots(2,2,figsize=(7.15,5.58))
    fig.subplots_adjust(left=.099,right=.978,bottom=.105,top=.946,wspace=.335,hspace=.485)
    a,b,c,d=axs.ravel()
    for ax,t in zip(axs.ravel(),['(a)  Route 421, component excess','(b)  Route 209, component excess',
                    '(c)  Spectral element, fundamental','(d)  Route 118, fundamental excess']):annotate(ax,t)
    for ax,label in [(a,'421'),(b,'209')]:
        arch=[v for v in data if v['table']=='anchor' and v['route_id']==label]
        rot=[v for v in data if v['table']=='rotation' and v['route_id']==label]
        x=[0,1,2,3,4] if label=='421' else [0,1,2,3]
        for sc,mark,col,offset,text in [('fund','o',C0,-.055,'Fundamental'),('guided','s',C1,.055,'Three modes')]:
            r=next(v for v in arch if v['scope']==sc and v['source']=='BeamPROP_2020.03')
            q=next(v for v in rot if v['scope']==sc)
            y=[val(r,'fft_low_db'),val(q,'predicted_rotation_only_db'),val(r,'fft_high_db'),val(r,'native_db')]
            if label=='421':
                w=next(v for v in arch if v['scope']==sc and v['source']=='BeamPROP_2026')
                y.append(val(w,'native_db'))
            ax.plot(np.array(x)+offset,y,c=col,ls='none',marker=mark,ms=4.8,label=text,mec='white',mew=.4)
        ax.axvline(2.5,ls=':',lw=.7,c='#667789')
        labels=['FFT\nlow','Phase\nonly','FFT\nhigh','BPM\nX*' if label=='421' else 'BPM\nU*']
        if label=='421':labels.append('BPM\nF')
        ax.set_xticks(x,labels)
        ax.set(xlim=(-.44,x[-1]+.45),ylabel='Excess loss (dB)')
        bot,top=ax.get_ylim();ax.set_ylim(bottom=bot-.12*(top-bot),top=top+.065*(top-bot))
        ax.tick_params(axis='x',pad=4)
    a.legend(loc='upper right',ncol=1,frameon=False,handlelength=1.07,handletextpad=.3,columnspacing=.9)
    b.text(.98,.94,'* 2020.03 reference',transform=b.transAxes,ha='right',va='top',fontsize=7.2,color=INK)
    items=[v for v in data if v['table']=='sem' and v['scope']=='fund' and v['dim']=='32']
    levels=['LL','LH','HL','HH','mean','root']
    for i,k in enumerate(['421','209']):
        q=next(v for v in items if v['name']==k)
        levels_h=[val(q,z+'_db') for z in levels]
        c.plot(np.arange(6),levels_h,ls='none',marker=['o','s'][i],color=[C0,C1][i],ms=4.6,label=k,mec='white',mew=.45)
    c.axvline(3.5,c='#667789',lw=.72,ls=':')
    c.set_xticks(range(6),['LL','LH','HL','HH','Mean','Root'])
    c.set(ylabel='Excess loss (dB)',xlim=(-.47,5.45),ylim=(.02,.48))
    c.legend(ncol=2,frameon=False,loc='upper right',handlelength=.84,handletextpad=.2,columnspacing=.84)
    for i,n in enumerate(['24','28','32']):
        r=next(v for v in data if v['table']=='sem' and v['scope']=='fund' and v['dim']==n and v['name']=='118')
        d.plot(np.arange(6)+(i-1)*.125,[val(r,z+'_db') for z in levels],ls='none',ms=4.35,
             marker=['^','s','o'][i],c=[C1,C2,C0][i],mew=.4,mec='white',label=n+' × '+n)
    d.axvline(3.5,c='#667789',lw=.72,ls=':')
    d.set_xticks(range(6),['LL','LH','HL','HH','Mean','Root'])
    d.set(ylabel='Excess loss (dB)',xlim=(-.47,5.45),ylim=(.102,.427))
    d.legend(loc='upper center',frameon=False,ncol=3,handlelength=.82,handletextpad=.28,columnspacing=.91,fontsize=7.24)
    for ax in (c,d):ax.set_xlabel('Longitudinal propagation model')
    return fig
def board(data):
    fig,axs=plt.subplots(1,2,figsize=(7.15,3.65))
    fig.subplots_adjust(left=.143,right=.974,bottom=.158,top=.831,wspace=.125)
    beam=[q for q in data if q['solver']=='BeamPROP_2026' and q['scope']=='fund']
    grids=[q['level'] for q in beam]
    labels=['LL','LH','HL','HH','mean','root',*grids]
    ticks=['Low (LL)','LH','HL','High (HH)','Mean','Root',*['BPM '+s for s in grids]]
    for ax,title,scope in zip(axs,['(a)  Fundamental','(b)  Three-mode sum'],['fund','guided']):
        annotate(ax,title)
        q=[v for v in data if v['scope']==scope]
        assert len(q)==18+len(grids)
        ax.axvspan(-.005,.005,fc='#e5eaf1',zorder=-1)
        ax.axvline(0,c=INK,lw=.77,ls=':')
        ax.axhline(5.5,c=INK,lw=.66,ls=':')
        for i,basis in enumerate(('24','28','32','')):
            sub=[v for v in q if v['basis']==basis]
            xs=[val(r,'delta_db') for r in sub]
            ys=[labels.index(r['level'])+((i-1)*.172 if i<3 else 0.) for r in sub]
            ax.plot(xs,ys,ls='none',marker=['^','s','o','D'][i],ms=4.44,c=[C1,C2,C0,INK][i],
                   mec='white',mew=.4,label=basis+' × '+basis if basis else 'BeamPROP 2026')
        ax.set_yticks(range(len(ticks)),ticks if ax is axs[0] else ['']*len(ticks))
        ax.set(xlim=(-.074,.077),ylim=(len(labels)-.52,-.53),xlabel='O2 − O0 total loss (dB)')
        ax.set_xticks([-.06,-.03,0,.03,.06])
        ax.tick_params(axis='y',pad=4)
    h,t=axs[0].get_legend_handles_labels()
    fig.legend(h,t,ncol=4,frameon=False,loc='upper center',handlelength=1.04,handletextpad=.24,
               columnspacing=1.52,bbox_to_anchor=(.548,.998))
    return fig
def main():
    d=Path.cwd();q=load(d/'input.json')
    assert d.is_relative_to(R/q['folder']) and q['table_sha256']==sha(d/'source.csv')
    rows=read(d/'source.csv');assert len(rows)==q['source_records']
    name=q['base'];f={'reference':optical,'model610':board}[q['style']](rows)
    table(d/(name+'_data.csv'),rows);export(f,d,name)
    save(d/'verified.json',dict(rows=len(rows),drawing_rows=len(rows),plan=sha(d/'input.json'),source_sha256=sha(d/'source.csv'),
         native_table=sha(d/(name+'_data.csv')),figure=name,script=sha(Path(__file__))))
if __name__=='__main__':main()
