"""Historical BeamPROP power accounting. Reconstruct from immutable monitor reductions.
No component residual is assigned to a unique physical loss mechanism.
"""
from phase_figures import *
import route_balance
D7=B/'figures'
def make():
    d=B/'historical_phase'
    assert load(d/'verified.json')['sections']==sha(d/'sections.csv')
    segments,routes,contrasts=route_balance.calculate(read(d/'sections.csv'),[])
    s=[q for q in segments if q['arc']]
    c=[q for q in contrasts if q['board']=='Z1778' and q['route_id']=='118' and q['grid_left']=='M' and q['grid_right']=='U']
    assert len(s)==103 and len(c)==9 and len(routes)==15
    assert all(v['change_window']<0 for v in s)
    assert min(v['guided_raw_db'] for v in s)>0
    assert sum(q['recovered_fund_over_005'] for q in s)==4
    D7.mkdir(exist_ok=True)
    table(D7/'Fig_P6_power_balance_segments.csv',segments)
    table(D7/'Fig_P6_power_balance_contrasts.csv',c)
    fig,axs=plt.subplots(2,2,figsize=(7.1,5.15))
    fig.subplots_adjust(left=.107,right=.981,bottom=.096,top=.936,wspace=.32,hspace=.48)
    a,b,e,g=axs.ravel()
    title='(a)  Measured transfer across 103 arcs'
    annotate(a,title)
    annotate(b,'(b)  Change in retained mode powers')
    annotate(e,'(c)  Route 118, arc at segment 6')
    annotate(g,'(d)  Route 118, cumulative U minus M')
    for ax in (a,b):
        ax.axhline(0,lw=.6,c=INK);ax.axvline(0,lw=.6,c=INK)
    a.plot([-.01,.132],[-.01,.132],ls=':',c='#788593',lw=1,zorder=1)
    a.axhspan(-.063,-.005,fc='#FCE9DF',zorder=-1)
    a.set(xlim=(-.006,.135),ylim=(-.059,.148),xlabel='Three-mode transfer loss (dB)',ylabel='Fundamental transfer loss (dB)')
    b.set(xlim=(-2.04,2.15),ylim=(-3.1,1.65),xlabel='Odd-mode change (% of input)',ylabel='Fundamental change (% of input)')
    b.plot([-1.6,2.15],[1.6,-2.15],ls=':',c='#788593',lw=1,zorder=1)
    for q in s:
        mark=q['recovered_fund_over_005'];ex=q['board']=='Z1778' and q['route_id']=='118' and q['tier']=='U' and q['segment']=='6'
        kw=dict(s=37 if ex else 22 if mark else 14,c=C1 if mark else C0,edgecolors=INK if ex else 'white',
                linewidths=.7 if ex else .35,marker='D' if ex else 'o',zorder=4 if ex else 3 if mark else 2,alpha=1 if mark else .8)
        a.scatter(q['guided_raw_db'],q['change_monitor_db'],**kw)
        b.scatter(100*q['change_odd'],100*q['change_fund'],**kw)
    a.text(.132,-.05,'Four returns > 0.005 dB',color=C1,ha='right',fontsize=7.25)
    b.text(1.98,1.14,'All arcs lose window power',color=INK,ha='right',fontsize=7.15)
    b.annotate('118 U',(-1.746,1.09),(-1.9,.19),fontsize=7.3,c=C1,arrowprops=dict(arrowstyle='-',lw=.7,color=INK))
    e.axhline(0,c=INK,lw=.7)
    for k,t in enumerate(['M','U']):
        q=next(v for v in s if v['board']=='Z1778' and v['route_id']=='118' and v['tier']==t and v['segment']=='6')
        vec=[100*q['change_'+v] for v in ('fund','odd','outside','window')]
        e.bar(np.arange(4)+(k-.5)*.355,vec,.34,color=[C1,C0][k],label='Grid '+t)
    e.set_xticks(range(4),['Fund.','Odd pair','Other','Window'])
    e.set(ylabel='Power change (% of input)',ylim=(-2.05,1.5))
    e.legend(loc='upper right',frameon=False,ncol=2,handlelength=1.2,columnspacing=1.)
    g.axvspan(5.5,7.5,zorder=-1,fc='#FCE9DF')
    g.axhline(0,c=INK,lw=.5)
    for key,color,style,label,marker in [
       ('monitor_db',INK,'-','Fundamental','o'),('window_db',C0,'--','Window','s'),
       ('outside_fraction_db',C2,'-.','Other fraction','^'),('odd_fraction_db',C1,':','Odd fraction','D')]:
        y=np.cumsum([q['right_minus_left_'+key] for q in c])
        g.plot(range(9),y,style,marker=marker,mfc='white',lw=1.35,ms=3.3,c=color,label=label)
    g.set(ylabel='Cumulative difference (dB)',xlabel='Segment index',xlim=(-.31,8.3),ylim=(-.184,.024))
    g.set_xticks(range(9))
    g.legend(loc='lower left',frameon=False,fontsize=7.3,handlelength=2.25)
    export(fig,D7,'Fig_P6_power_balance')
if __name__=='__main__':make()
