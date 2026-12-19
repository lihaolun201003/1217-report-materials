"""Snapshot figures for conditional receiver and polarization comparisons."""
from phase_figures import *
def receiver(data):
    groups=defaultdict(list)
    for r in data:groups[r['table']].append(r)
    names=['O0','O1','O2'];colors=[INK,C1,C0];marks=['s','^','o']
    styles=['-','--','-.']
    fig,axs=plt.subplots(2,2,figsize=(7.15,5.56))
    fig.subplots_adjust(left=.105,right=.98,bottom=.10,top=.946,wspace=.346,hspace=.505)
    a,b,c,d=axs.ravel()
    for ax,t in zip(axs.ravel(),['(a)  Fundamental excess, route 610 (M)','(b)  Change relative to O0 (M)',
          '(c)  Equal odd-mode collection','(d)  Independent odd-mode collection']):annotate(ax,t)
    for i,label in enumerate(names):
        seq=[u for u in groups['stages'] if u['board']==label and u['stage']!='ports_and_straight_reference']
        assert len(seq)==6
        change=[val(x,'cumulative_fund_db') for x in seq]
        a.plot(np.arange(6),change,c=colors[i],ls=styles[i],marker=marks[i],ms=4.4,mew=.5,mec='white',label=label)
    a.set_xticks(range(6),['First\ndrop','First\nturn','Middle\nrise','Second\nturn','Last\nrise','Exit'])
    a.set(ylabel='Cumulative loss (dB)',ylim=(.097,.41))
    a.legend(frameon=False,loc='upper left',ncol=3,handlelength=1.65,columnspacing=.71,handletextpad=.25)
    a.tick_params(axis='x',length=2,labelsize=7.35,pad=3)
    for i,label in enumerate(['O1-O0','O2-O0']):
        q=next(z for z in groups['attribution'] if z['contrast']==label)
        y=[val(q,'delta_'+v+'_db') for v in ['propagation','window','outside_fraction','odd_fraction','total']]
        bars=b.bar(np.arange(5)+(.17 if i else -.17),y,.312,color=colors[i+1],label=names[i+1]+' − O0',lw=.56,edgecolor='white')
        assert abs(sum(y[:4])-y[-1])<1e-10
    b.set_xticks(range(5),['Length','Window','Outside\nbasis','Odd\nmodes','Total'])
    b.set(ylabel='Loss difference (dB)',ylim=(-.053,.029))
    b.axhline(0,lw=.66,c=INK)
    b.legend(ncol=2,frameon=False,loc='upper right',handlelength=1.2,columnspacing=.85)
    b.tick_params(axis='x',length=2,labelsize=7.25,pad=3)
    c.axhspan(-.005,.005,fc='#e8edf3',lw=0,zorder=-1)
    c.axhline(0,c=INK,lw=.68)
    for i,(code,color,style) in enumerate([('O2-O0',C0,'-'),('O2-O1',C1,'--'),('O1-O0',INK,'-.')]):
        q=next(v for v in groups['thresholds'] if v['contrast']==code)
        points=[u for u in groups['curves'] if u['contrast']==code]
        x=np.array([val(w,'odd_efficiency') for w in points])
        y=np.array([val(w,'delta_loss_db') for w in points])
        c.plot(x,y,c=color,ls=style,label=code.replace('-',' − '))
        h=val(q,'eta_equal_loss')
        if h is None:continue
        low,high=val(q,'eta_readout_min'),val(q,'eta_readout_max')
        c.plot([low,high],[0.,0.],lw=3,c=color,alpha=.85)
        c.plot(h,0.,'o',ms=4,mec=color,mfc='white',mew=1.)
        c.text(h-.014 if i==0 else h+.012,.004 if i==0 else -.006,f'{h:.3f}',color=color,
            ha='right' if i==0 else 'left',va='bottom' if i==0 else 'top',fontsize=7.1)
        intercept=val(q,'power_difference_intercept')
        ratio=-(intercept+val(q,'power_difference_oddX')*x)/val(q,'power_difference_oddY')
        d.plot(x,ratio,c=color,ls=style,lw=1.6)
        d.plot(h,h,'o',mec=color,mfc='white',ms=4,mew=1.,zorder=4)
    c.set(xlim=(0,1),ylim=(-.048,.052),xlabel='Common odd-mode collection efficiency',
          ylabel='Total loss difference (dB)')
    c.legend(ncol=3,frameon=False,loc='upper center',fontsize=6.95,columnspacing=.75,handletextpad=.3,handlelength=1.36)
    d.plot([0,1],[0,1],ls=':',lw=.89,c=INK)
    d.set(xlim=(0,1),ylim=(0,1),xlabel='X-odd collection efficiency',ylabel='Y-odd collection efficiency')
    d.text(.02,.866,'O2 = O0',fontsize=7.55,c=C0,ha='left',va='top')
    d.text(.02,.362,'O2 = O1',fontsize=7.55,c=C1,ha='left',va='bottom')
    d.text(.59,.74,'O1 lower loss',color=INK,ha='center',va='center',fontsize=7.85)
    d.text(.59,.15,'O2 lower loss',color=INK,ha='center',va='center',fontsize=7.85)
    return fig
def vector(data):
    fig,(a,b)=plt.subplots(1,2,figsize=(7.14,3.07))
    fig.subplots_adjust(left=.094,right=.98,bottom=.205,top=.9,wspace=.335)
    annotate(a,'(a)  Vector transfer within the odd family')
    annotate(b,'(b)  Retained Y-odd phase, route 421')
    source=[w for w in data if w['table']=='vector']
    by={(q['profile'],q['source_rid'],q['axis']):q for q in source}
    labels=['209','118_S3','421','118']
    names=[k for k in ('ref','ref2','ref_7m','ref_7w','w35','w42','r35','u35') if (k,'421','Ex_oddY') in by]
    reference=[w for w in data if w['table']=='scalar']
    for col,mark,pol,tag,dx in [(C0,'o','Ex_oddY','X polarized',-.075),(C1,'^','Ey_oddY','Y polarized',.075)]:
        for i,sequence in enumerate(labels):
            v=[100*val(by[x,sequence,pol],'power_to_other_axis_and_polarization') for x in names]
            x=i+dx
            a.plot([x,x],[min(v),max(v)],c=col,lw=.8)
            a.scatter(x+(np.arange(len(v))-(len(v)-1)/2)*.014,v,c=col,alpha=.68,s=11,marker=mark,lw=.35,edgecolors='white')
        y=[val(by[x,'421',pol],'relative_phase_deg') for x in names]
        b.scatter(np.arange(len(y))+dx,y,s=26,lw=.45,edgecolors='white',marker=mark,color=col,label=tag,zorder=3)
    handles,labs=b.get_legend_handles_labels()
    a.legend(handles,labs,frameon=False,ncol=2,loc='upper left',handlelength=.85,handletextpad=.25,columnspacing=1.05,fontsize=7.5)
    a.set_xticks(range(4),['209\n8.05','118a\n27.96','421\n28.88','118b\n104.74'])
    a.set(xlabel='Route and straight length (mm)',ylabel='Power in the other axis and polarization (%)',
          xlim=(-.45,3.46),ylim=(0,83))
    for name,col,lab in [('FFT_legacy',C2,'FFT, F'),('BeamPROP_2026',INK,'BeamPROP 2026, F')]:
        q=next(w for w in reference if w['scalar_source']==name and w['tier']=='F')
        y=val(q,'scalar_advance_deg')
        b.axhline(y,c=col,ls='--' if col==INK else ':',lw=1.13)
        b.text(-.31,y+2.,lab,ha='left',va='bottom',fontsize=7.05,c=col)
    labels=[]
    for key in names:
        q=by[key,'421','Ex_oddY'];labels.append(f"{val(q,'h_um'):g}\n{val(q,'pad_um'):g}"+('²' if q['order']=='2' else ''))
    b.set_xticks(range(len(labels)),labels)
    b.tick_params(axis='x',labelsize=6.95)
    bottom=min(-72.,min(val(x,'relative_phase_deg') for x in source if x['source_rid']=='421')-8.)
    top=max(58.,max(val(x,'relative_phase_deg') for x in source if x['source_rid']=='421')+8.)
    b.set(xlabel='Mesh pitch / half-width (µm)',ylabel='Relative phase (degrees)',
          xlim=(-.52,len(names)-.44),ylim=(bottom,top))
    return fig
def main():
    d=Path.cwd();q=load(d/'input.json')
    assert d.is_relative_to(R/q['folder']) and q['table_sha256']==sha(d/'source.csv')
    rows=read(d/'source.csv');assert len(rows)==q['source_records']
    name=q['base']
    f={'receiver':receiver,'vector':vector}[q['style']](rows)
    table(d/(name+'_data.csv'),rows);export(f,d,name)
    save(d/'verified.json',dict(rows=len(rows),drawing_rows=len(rows),plan=sha(d/'input.json'),source_sha256=sha(d/'source.csv'),
         native_table=sha(d/(name+'_data.csv')),figure=name,script=sha(Path(__file__))))
if __name__=='__main__':main()
