"""Trace the same-carrier discrepancy through the archived final-bend modal basis."""
from phase_figures import *
def draw(rows):
    fig,aa=plt.subplots(2,2,figsize=(7.06,5.84))
    fig.subplots_adjust(left=.107,right=.975,top=.948,bottom=.178,hspace=.51,wspace=.32)
    colors={'fund':C0,'guided':C1,'window':C2}
    glyph={'auto':'o','low':'s','high':'^'}
    for k,rid in enumerate(('209','421')):
        a,b=aa[:,k]
        data=[r for r in rows if r['route_id']==rid and r['part']=='phase']
        trials=[r for r in rows if r['route_id']==rid and r['part']=='conditions']
        assert len(data)==361 and len(trials)==9
        phases=[val(r,'phase_shift_deg') for r in data]
        assert phases==list(range(-180,181))
        active=[val(r,'native_minus_fft_phase_deg') for r in trials]
        lo=min(-10.,10.*np.floor(min(active)/10)-5)
        hi=max(30.,10.*np.ceil(max(active)/10)+8)
        a.set_xlim(lo,hi);a.axvline(0,color='#536270',ls=':',lw=.85)
        deltas=[];tops=[]
        for j,sc in enumerate(('fund','guided','window')):
            color=colors[sc];v=[val(r,sc+'_db') for r in data]
            a.plot(phases,v,c=color,linewidth=1.5)
            a.scatter([0],[v[180]],marker='|',s=34,linewidth=.95,c=color,zorder=3)
            tops.extend(value for x,value in zip(phases,v) if lo-1<=x<=hi+1)
            for i,op in enumerate(('low','auto','high')):
                r=next(t for t in trials if t['scope']==sc and t['native_variant']==op)
                assert abs(v[180]-val(r,'raw_fft_low_db'))<1e-8
                deg=val(r,'native_minus_fft_phase_deg');actual=val(r,'native_db')
                tops.append(actual)
                a.scatter([deg],[actual],marker=glyph[op],s=41 if op=='auto' else 19,
                        facecolor=color if op=='high' else 'white',edgecolor=color,lw=1.,zorder=4 if op=='high' else 3)
                pos=i+(j-1)*.235
                y1=val(r,'after_phase_gap_db');y2=val(r,'after_amplitude_phase_gap_db')
                deltas.extend((y1,y2))
                b.plot([pos,pos],[y1,y2],color=color,lw=1.25,zorder=2)
                b.scatter([pos],[y1],s=37,facecolor='white',edgecolor=color,lw=1.05,zorder=3)
                b.scatter([pos],[y2],s=12,c=color,lw=0,zorder=4)
        dy=max(tops)-min(tops)
        a.set_ylim(min(tops)-.085*dy,max(tops)+.095*dy)
        a.set_xlabel('Y-odd phase change at the final bend (deg)')
        if k==0:a.set_ylabel('Excess loss (dB)')
        annotate(a,('a' if k==0 else 'b')+'   Route '+rid+'   /   Fixed FFT response')
        half=max(.006, .0025*np.ceil(max(abs(v) for v in deltas)*1.10/.0025))
        b.axhspan(-.005,.005,color='#DBEDF3',alpha=.65,zorder=-1)
        b.axhline(0,c='#60717A',lw=.6)
        b.axhline(.005,c='#6B8593',ls=':',lw=.85);b.axhline(-.005,c='#6B8593',ls=':',lw=.85)
        b.set_ylim(-half,half);b.set_xlim(-.52,2.52)
        b.set_xticks([0,1,2],['Low','Auto','High'])
        b.set_xlabel('Native reference wavenumber')
        if k==0:b.set_ylabel('FFT minus native (dB)')
        annotate(b,('c' if k==0 else 'd')+'   Route '+rid+'   /   Residual after substitution')
    legend=[Line2D([0],[0],color=colors[k],lw=1.55,label=name) for k,name in [('fund','Fundamental'),('guided','Three guided modes'),('window','Window')]]
    fig.legend(handles=legend,loc='center',bbox_to_anchor=(.53,.092),ncol=3,frameon=False,columnspacing=2.0)
    symbols=[Line2D([0],[0],color=INK,marker=glyph[t],markerfacecolor='white' if t!='high' else INK,ms=4.0,ls='',label='Native '+t) for t in ('low','auto','high')]
    fig.legend(handles=symbols,loc='center',bbox_to_anchor=(.53,.060),ncol=3,frameon=False,columnspacing=1.4,handlelength=1.0)
    edits=[Line2D([0],[0],color=INK,marker='o',markerfacecolor=c,ms=4. if c=='white' else 3.,ls='',label=name)
       for name,c in [('Phase only', 'white'),('Phase and amplitude',INK)]]
    fig.legend(handles=edits,loc='center',bbox_to_anchor=(.53,.027),ncol=2,frameon=False,columnspacing=1.8,handlelength=1.0)
    return fig
def main():
    d=Path.cwd();p=load(d/'input.json');assert p['style']=='prefix_phase' and d.parent.parent==P
    assert p['table_sha256']==sha(d/'source.csv')
    rows=read(d/'source.csv');assert len(rows)==p['source_records']==740
    name=p['base'];fig=draw(rows)
    table(d/(name+'_data.csv'),rows);export(fig,d,name)
    save(d/'verified.json',dict(rows=len(rows),drawing_rows=len(rows),plan=sha(d/'input.json'),
        source_sha256=sha(d/'source.csv'),native_table=sha(d/(name+'_data.csv')),figure=name,script=sha(Path(__file__))))
if __name__=='__main__':main()
