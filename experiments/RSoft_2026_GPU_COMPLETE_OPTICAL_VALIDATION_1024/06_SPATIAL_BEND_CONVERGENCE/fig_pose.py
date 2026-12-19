"""Conditional equal-pose phase diagrams. All source banks are immutable scheduled outputs."""
from phase_figures import *
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch
from pose_extrema import direct
cases=('ed6a9b71b240','80703a2e93ce')
def surface(v):
    d=R/v['matrix'];assert sha(d)==v['matrix_sha']
    p=R/v['protocol'];assert sha(p)==v['protocol_sha']
    arms=load(p)['labels'][v['pair']]['arms']
    x=np.arange(-180.,180.01,2.);y=np.arange(0.,2.50001,.025)
    phi,eta=np.meshgrid(np.radians(x),y*.01)
    u=np.stack([np.sqrt(1.-eta),np.zeros_like(phi),np.sqrt(eta)*np.exp(1j*phi)])
    assert np.max(abs(np.sum(abs(u)**2,axis=0)-1))<1e-12
    W=u.reshape(3,-1)
    def one(t,term,model):
        T,U=t[arms[term]['name']+'_'+model]
        reply=-20*np.log10(abs((T[:1]@W)/(U[:1]@W)))+.005*arms[term]['length_mm']
        return reply.reshape(phi.shape)
    with np.load(d,allow_pickle=False) as t:
        z=[one(t,'F',m)-one(t,'E',m) for m in ['h28w','s28w']]
    assert np.ptp(z[0][0])<1.e-12 and np.ptp(z[1][0])<1.e-12
    return x,y,z
def draw(rows):
    fig,aa=plt.subplots(2,2,figsize=(7.07,5.91))
    fig.subplots_adjust(left=.092,right=.978,bottom=.184,top=.946,hspace=.478,wspace=.34)
    a,b,c,d=aa.ravel();derived=[]
    shade=LinearSegmentedColormap.from_list('matched',['#2266A3','#8AB6D7','#F8FBFC','#F8AE82','#BD4029'])
    arows=[q for q in rows if q['part']=='population' and q['contrast']=='F-E']
    assert len(arows)==12
    X=np.arange(6)
    for sc,color,off,name in (('fund',C0,-.18,'Fundamental'),('guided',C1,.18,'Three guided modes')):
        vals=sorted([q for q in arows if q['scope']==sc],key=lambda r:float(r['eta']))
        assert all(int(r['pairs'])==42 for r in vals)
        y=[int(r['opposite_to_pure']) for r in vals]
        bars=a.bar(X+off,y,width=.35,color=color,label=name)
        a.bar_label(bars,padding=1,fontsize=6.8)
    a.set_xticks(X,['0','0.1','0.5','1','2','5'])
    a.set_xlabel('Power in both odd modes (%)')
    a.set_ylabel('Reversals out of 42')
    a.set_ylim(0,44);a.set_yticks([0,10,20,30,40])
    a.legend(frameon=False,loc='upper left',handlelength=1.1,borderpad=.2)
    annotate(a,'a   Paired E and F designs')
    combos=['Dhalf-D','E-D','E-Dhalf','F-D','F-Dhalf'];Y=np.arange(len(combos))
    for sc,color,off in (('fund',C0,-.19),('guided',C1,.19)):
        vals=[next(q for q in rows if q['part']=='population' and q['scope']==sc and q['contrast']==k) for k in combos]
        n=[int(r['opposite_to_pure']) for r in vals]
        bars=b.barh(Y+off,n,height=.36,color=color)
        b.bar_label(bars,labels=[str(v)+' / '+str(q['pairs']) for v,q in zip(n,vals)],padding=1.5,fontsize=6.7)
    b.set_xlim(0,31.5);b.set_xticks([0,5,10,15,20,25,30])
    b.set_yticks(Y,['D½ − D','E − D','E − D½','F − D','F − D½']);b.invert_yaxis()
    b.set_xlabel('Reversals at 1% odd-mode power')
    annotate(b,'b   Conventional lift controls')
    b.grid(False);b.grid(axis='x',color='#DCE3E9',lw=.4)
    for ax,pair,label in zip([c,d],cases,['c   E/F pair at 5°, +200 µm','d   E/F pair at 10°, +250 µm']):
        asset=next(r for r in rows if r['part']=='operator' and r['pair']==pair)
        x,y,z=surface(asset)
        img=ax.pcolormesh(x,y,z[0],cmap=shade,vmin=-.65,vmax=.65,shading='nearest',rasterized=True)
        ax.contour(x,y,z[0],levels=[-.005],colors=INK,linewidths=1.1)
        ax.contour(x,y,z[1],levels=[-.005],colors='#207146',linestyles='dashed',linewidths=.86)
        for phase in ([-90.,90.] if pair==cases[0] else [-90.]):
            ax.scatter([phase],[1.],s=24,zorder=5,c='white',edgecolors=INK,lw=.9)
            trial=next(r for r in rows if r['part']=='native_test' and r['pair']==pair and float(r['phase_y_deg'])==phase)
            assert abs(val(trial,'F_minus_E_total_db')-z[0][40,int((phase+180)/2)])<1e-10
        ax.set_xlim(-180,180);ax.set_xticks([-180,-90,0,90,180]);ax.set_ylim(0,2.5)
        ax.set_xlabel('Input phase of odd Y (deg)')
        ax.set_ylabel('Power in odd Y (%)')
        annotate(ax,label);ax.grid(False)
        for j,power in enumerate(y):
            for i,phase in enumerate(x):
                derived.append(dict(part='surface',pair=pair,x_power=0,y_power_percent=power,phase_deg=phase,
                    F_minus_E_fund_h28w_db=z[0][j,i],F_minus_E_fund_s28w_db=z[1][j,i],matrix_sha=asset['matrix_sha']))
    handles=[Line2D([0],[0],color=INK,lw=1.1,label='Square-root boundary'),
             Line2D([0],[0],color='#207146',lw=1.,ls='--',label='Paraxial boundary'),
             Line2D([0],[0],marker='o',color=INK,markerfacecolor='white',ls='none',ms=4,label='Native test input')]
    fig.legend(handles=handles,loc='center',bbox_to_anchor=(.535,.092),ncol=3,frameon=False,handlelength=2.2,columnspacing=1.65)
    bar=fig.colorbar(img,cax=fig.add_axes([.25,.054,.56,.013]),orientation='horizontal',ticks=[-.6,-.3,0,.3,.6])
    bar.ax.tick_params(labelsize=7,axis='x',pad=2)
    fig.text(.53,.009,'Fundamental loss difference, F − E (dB)',ha='center',fontsize=8)
    return fig,derived
def main():
    d=Path.cwd();q=load(d/'input.json')
    assert q['style']=='modal_pose' and d.parent.parent==B and q['table_sha256']==sha(d/'source.csv')
    rows=read(d/'source.csv');assert len(rows)==q['source_records']==27
    name=q['base'];fig,derived=draw(rows)
    table(d/(name+'_data.csv'),rows+derived);export(fig,d,name)
    save(d/'verified.json',dict(rows=len(rows),drawing_rows=len(rows)+len(derived),plan=sha(d/'input.json'),
         source_sha256=sha(d/'source.csv'),native_table=sha(d/(name+'_data.csv')),figure=name,script=sha(Path(__file__))))
if __name__=='__main__':main()
