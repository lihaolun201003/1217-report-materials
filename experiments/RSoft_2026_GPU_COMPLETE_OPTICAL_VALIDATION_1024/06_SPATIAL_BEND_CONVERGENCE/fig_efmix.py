"""Two equal-pose comparisons at one percent power in the odd Y mode."""
from phase_figures import *
from matplotlib.patches import Patch
NAME='Fig_P6_incident_phase'
PAIRS=('ed6a9b71b240','80703a2e93ce')
def draw(rows):
    fig,aa=plt.subplots(2,2,figsize=(7.2,5.65))
    fig.subplots_adjust(left=.102,right=.979,bottom=.182,top=.947,wspace=.265,hspace=.365)
    shade='#DBEFE7';base='#616B75';native='#71134A'
    for i,scope in enumerate(('fund','guided')):
        for j,pair in enumerate(PAIRS):
            title=('Fundamental' if i==0 else 'Three guided modes')
            desc=['5°  /  +200 µm','10°  /  +250 µm'][j]
            a=aa[i,j];data=[r for r in rows if r['pair']==pair and r['scope']==scope]
            native_m=[r for r in data if r['part']=='measurement']
            curves=[r for r in data if r['part']=='curve']
            assert len(curves)==361 and len(native_m)==(3 if j==0 else 2)
            x=np.array([val(t,'phi_deg') for t in curves])
            assert np.array_equal(x,np.arange(-180,181))
            for u in data:
                if u['part']=='interval' and u['lower']=='F':
                    a.axvspan(val(u,'begin_deg'),val(u,'end_deg'),color=shade,zorder=-3)
            y=lambda label:np.array([val(v,label) for v in curves])
            lo,hi=y('low_db'),y('high_db')
            a.fill_between(x,lo,hi,color='#BFCAD5',alpha=.55,lw=0,zorder=0)
            a.axhline(0,c='#80919C',lw=.7,zorder=1)
            pure=next(val(r,'delta_total_db') for r in native_m if r['launch']=='pure')
            a.axhline(pure,c=base,ls=(0,(2,2)),lw=1.05,zorder=1)
            a.plot(x,y('h28w'),color=C0,lw=1.65,zorder=2)
            a.plot(x,y('s28w'),color=C1,lw=1.1,ls=(0,(4,2)),zorder=3)
            for r in native_m:
                if r['launch']=='pure':continue
                pos=90 if r['launch']=='plus' else -90
                a.scatter(pos,val(r,'delta_total_db'),marker='D',s=28,facecolor=native,edgecolor='white',lw=.68,zorder=4)
                for m in ('h','s'):
                    assert abs(val(r,m+'_predicted_db')-y(m+'28w')[pos+180])<1e-9
            a.set_xlim(-180,180)
            a.set_xticks([-180,-90,0,90,180])
            if i:a.set_xlabel('Y-odd phase at launch (deg)')
            if not j:a.set_ylabel('F minus E total loss (dB)')
            span=max(hi)-min(lo)
            a.set_ylim(min(lo)-.12*span,max(hi)+.112*span)
            annotate(a,'abcd'[2*i+j]+'   '+title+'     '+desc)
    first=[Line2D([],[],color=C0,lw=1.65,label='Square root, 28'),
           Line2D([],[],color=C1,lw=1.1,ls=(0,(4,2)),label='Paraxial, 28'),
           Patch(facecolor='#DAE1E8',lw=0,label='Six model settings')]
    second=[Line2D([],[],marker='D',color=native,ms=4.,ls='',label='BeamPROP M, 1% Y-odd'),
            Line2D([],[],color=base,lw=1.1,ls=(0,(2,2)),label='BeamPROP M, pure'),
            Patch(facecolor=shade,lw=0,label='All six favor F by > 0.005 dB')]
    fig.legend(handles=first,loc='center',bbox_to_anchor=(.527,.067),frameon=False,ncol=3,columnspacing=1.9)
    fig.legend(handles=second,loc='center',bbox_to_anchor=(.527,.032),frameon=False,ncol=3,columnspacing=1.55)
    return fig
def main():
    d=Path.cwd();meta=load(d/'input.json')
    assert d.parent.parent==B and meta['style']=='incident_phase' and meta['base']==NAME
    assert sha(d/'source.csv')==meta['table_sha256']
    rows=read(d/'source.csv');assert len(rows)==meta['source_records']
    fig=draw(rows)
    table(d/(NAME+'_data.csv'),rows);export(fig,d,NAME)
    save(d/'verified.json',dict(rows=len(rows),drawing_rows=len(rows),plan=sha(d/'input.json'),
        source_sha256=sha(d/'source.csv'),native_table=sha(d/(NAME+'_data.csv')),figure=NAME,script=sha(Path(__file__))))
if __name__=='__main__':main()
