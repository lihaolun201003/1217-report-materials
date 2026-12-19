"""Render from a snapshot and verified underlying native observations.
Used by figure_queue.py with one new per-job directory.
"""
from phase_figures import *
def analytic(p):
    L=p['s1_mm']-p['s0_mm'];P0=np.asarray(p['p']);t=np.array(p['t']);s=np.linspace(0,L,max(int(L*70),25))
    if p['center'] is None:xyz=P0[None,:]+s[:,None]*t
    else:
        C=np.array(p['center']);r=p['radius_mm'];u=P0-C
        xyz=C[None,:]+u*np.cos(s[:,None]/r)+t*r*np.sin(s[:,None]/r)
    assert np.linalg.norm(xyz[-1,:]-np.asarray(p['q']))<1e-9
    return s+p['s0_mm'],xyz
def pilot(rows):
    source=[]
    db={**load(SW/'initial.json'),**load(SW/'adaptive.json')}
    fig,axs=plt.subplots(3,2,figsize=(7.1,6.45))
    fig.subplots_adjust(left=.088,right=.983,bottom=.076,top=.947,wspace=.29,hspace=.46)
    for j,pair in enumerate(['9b520a1faf1f','a73f055f7914']):
        q=next(u for u in rows if u['pair']==pair and u['scope']=='fund')
        obs=next(u for u in rows if u['pair']==pair and u['scope']=='guided')
        assert q['E_local_ok']=='True' and q['F_local_ok']=='False' and q['grid']=='M'
        a,b,c=axs[:,j]
        annotate(a,['(a)  5° bend, 50 µm rise','(b)  30° bend, 50 µm rise'][j])
        annotate(b,['(c)  Fundamental excess loss','(d)  Fundamental excess loss'][j])
        annotate(c,['(e)  Odd-mode pair','(f)  Odd-mode pair'][j])
        end=0.
        for arm,color,style in [('E',C0,'-'),('F',C1,'--')]:
            name='s'+pair+arm
            v=db[name];seq=v['analytic']
            info=load(R/q[arm+'_evidence'])
            path=R/info['path'];ref=R/info['ref_path']
            assert info['name']==name and sha(path/'out.mon')==info['monitor_sha256']
            assert sha(ref/'out.mon')==info['reference_sha256']
            d=load(path/'case.json');assert np.allclose(v['sequence'],d['sequence'],rtol=0,atol=1e-12)
            raw=readmon(path/'out.mon');control=readmon(ref/'out.mon')
            idx=np.searchsorted(control[:,0],raw[:,0])
            assert np.array_equal(control[idx,0],raw[:,0])
            x=(raw[:,0]-float(info['lead_um']))*.001
            plus=raw[:,3]+raw[:,4]
            direct=-10*np.log10(raw[:,1]/control[idx,1])
            guided=-10*np.log10((raw[:,1]+plus)/(control[idx,1]+control[idx,3]+control[idx,4]))
            for arr,z in [(direct,q),(guided,obs)]:
                assert abs(arr[-1]-float(z[arm+'_db']))<1e-9
            end=max(end,x[-1])
            if j==0:label='E, inclined pair' if arm=='E' else 'F, through ramp'
            else:label=arm
            for i,part in enumerate(seq):
                s,xyz=analytic(part)
                a.plot(s,xyz[:,2]*1e3,c=color,ls=style,lw=1.45,label=label if i==0 else None)
                source.extend(dict(pair=pair,arm=arm,source='analytic_geometry',station_mm=t,x_mm=row[0],y_mm=row[1],z_um=row[2]*1e3,
                    segment=i,case=info['id'],local_geometry_ok=q[arm+'_local_ok']) for t,row in zip(s,xyz))
            b.plot(x,direct,c=color,ls=style,lw=1.2)
            b.plot(x[-1],direct[-1],'o',c=color,ms=3,mec='white',mew=.4)
            c.plot(x,100*plus,c=color,ls=style,lw=1.1)
            # Plot all native positions. The abscissa includes the lead and output planes.
            source.extend(dict(pair=pair,arm=arm,source='native_2026_M',station_mm=t,loss_fund_db=f,loss_guided_db=g,
               odd_power=o,window_power=w,case=info['id'],monitor_sha256=info['monitor_sha256'],reference_sha256=info['reference_sha256'],
               local_geometry_ok=q[arm+'_local_ok']) for t,f,g,o,w in zip(x,direct,guided,plus,raw[:,2]))
        for ax in [a,b,c]:ax.set_xlim(-.16,end+.08)
        if j==0:a.legend(loc='upper left',frameon=False,fontsize=7.5,handlelength=2.6)
        a.set_ylabel('Height (µm)')
        a.set_ylim(-3,55)
        b.set_ylabel('Loss (dB)')
        b.text(.027,.92,'F − E = '+f'{float(q["F_minus_E_db"]):+.4f} dB',transform=b.transAxes,va='top',fontsize=7.75)
        b.set_ylim(top=b.get_ylim()[1]*1.2)
        c.set_xlabel('Arc length (mm)');c.set_ylabel('Power (% of input)')
    return fig,source
def pressure(rows):
    from process_pairs import SCENARIOS
    order={k:n for n,k in enumerate(SCENARIOS)}
    assert len(set(v['scenario'] for v in rows))==len(rows) and all(v['scope']=='fund' for v in rows)
    labels={'width_minus':'Core 6.75 µm','width_plus':'Core 7.25 µm','contrast_minus':'Index 1.506175','contrast_plus':'Index 1.506825',
            'lambda_minus':'λ 1.29 µm','lambda_plus':'λ 1.33 µm','pitch_minus':'Height ×0.98','pitch_plus':'Height ×1.02',
            'xy_minus':'In-plane ×0.999','xy_plus':'In-plane ×1.001'}
    data=sorted(rows,key=lambda v:order[v['scenario']])
    m=len(data)
    for v in data:
        assert int(v['N'])==1024 and int(v['n_lower_over005'])+int(v['n_within005'])+int(v['n_higher_over005'])==1024
        assert abs(val(v,'O2_maximum_db')-val(v,'O0_maximum_db')-val(v,'max_contrast_db'))<1e-11
    fig,(a,b)=plt.subplots(1,2,figsize=(7.1,2.35+.208*m),gridspec_kw={'width_ratios':[1.32,1]})
    fig.subplots_adjust(left=.18,right=.972,bottom=.144,top=.835,wspace=.15)
    y=np.arange(m)
    for ax in (a,b):
        ax.tick_params(top=False,right=False,direction='out')
        ax.set_yticks(y);ax.set_ylim(m-.49,-.51)
        ax.set_axisbelow(True)
        ax.grid(axis='y',lw=.55,c='#DEE4E9')
    a.set_yticklabels([labels[q['scenario']] for q in data]);b.set_yticklabels([])
    baseline=val(data[0],'baseline_max_contrast_db')
    a.axvline(baseline,ls=':',c=INK,lw=.9)
    a.axvline(0,c='#8D959C',lw=.7)
    a.axvspan(-.005,.005,fc='#EDF0F3',zorder=-1)
    plots=[]
    for field,label,color,mark in [('mean_contrast_db','Mean',C0,'s'),('p95_contrast_db','P95',C2,'^'),('max_contrast_db','Peak',C1,'o')]:
        h=a.scatter([val(q,field) for q in data],y,s=25,c=color,marker=mark,edgecolors='white',lw=.5,zorder=4,label=label)
        plots.append(h)
    plots.append(Line2D([],[],ls=':',color=INK,lw=.9,label='Nominal peak'))
    a.set_xlabel('O2 minus O0, loss statistic (dB)')
    a.margins(x=.07)
    a.legend(handles=plots,loc='lower center',bbox_to_anchor=(.5,1.006),ncol=4,fontsize=7.05,frameon=False,columnspacing=.7,handletextpad=.2,handlelength=1.4)
    pos=[int(v['n_higher_over005']) for v in data]
    neg=[int(v['n_lower_over005']) for v in data]
    b.barh(y,neg,height=.36,color=C0,label='O2 lower')
    b.barh(y,pos,height=.36,left=neg,color=C1,label='O2 higher')
    for i,(n,p) in enumerate(zip(neg,pos)):
        b.text(n/2,i,str(n),ha='center',va='center',fontsize=7.1,c='white')
        b.text(n+p+4,i,str(p),ha='left',va='center',fontsize=7.1,c=C1)
    b.set_xlim(0,(max(np.array(neg)+np.array(pos))+43))
    b.set_xlabel('Routes with |Δloss| > 0.005 dB')
    b.legend(loc='lower center',bbox_to_anchor=(.5,1.006),ncol=2,frameon=False,fontsize=7.05,columnspacing=1.,handlelength=1.3)
    a.text(0,1.116,'(a)  Paired process scenarios',transform=a.transAxes,weight='bold',fontsize=8.7)
    b.text(0,1.116,'(b)  Counts among 1024 routes',transform=b.transAxes,weight='bold',fontsize=8.7)
    return fig,rows
def fignative610(rows):
    assert len(rows)==3 and {q['board'] for q in rows}=={'O0','O1','O2'}
    cases=sorted(rows,key=lambda q:q['board'])
    assert {q['tier'] for q in cases}=={'M'}
    assert len({q['reference_sha'] for q in cases})==1
    reference=B/'jobs/ruler_route_M/out.mon'
    assert sha(reference)==cases[0]['reference_sha']
    ref=readmon(reference)
    fig,axs=plt.subplots(2,2,figsize=(7.1,5.45))
    fig.subplots_adjust(left=.093,right=.986,bottom=.092,top=.94,wspace=.295,hspace=.48)
    a,b,c,d=axs.ravel()
    annotate(a,'(a)  Route 610, vertical position')
    annotate(b,'(b)  Continuous fundamental excess')
    annotate(c,'(c)  Odd-mode content near the output')
    annotate(d,'(d)  Fundamental loss with propagation')
    out=[]
    for i,(q,col,style) in enumerate(zip(cases,[INK,C1,C0],['-','--','-.'])):
        folder=R/q['case'];u=load(folder/'case.json')
        assert u['details']['route_sha256']==q['geometry'] and sha(folder/'out.mon')==q['monitor']
        tag=q['board'];mm=val(q,'length_mm')
        pieces=[analytic(x) for x in u['details']['analytic']]
        s=np.concatenate([v[0] for v in pieces]);xyz=np.concatenate([v[1] for v in pieces])
        assert abs(s[-1]-mm)<1e-8
        a.plot(s,xyz[:,2]*1.e3,color=col,ls=style,lw=1.3,label=tag)
        out.extend(dict(series='centerline',board=tag,s_mm=v,x_mm=x[0],y_mm=x[1],z_um=x[2]*1.e3)
                      for v,x in zip(s,xyz))
        h=readmon(folder/'out.mon')
        assert np.array_equal(h[:,0],ref[:len(h),0])
        x=(h[:,0]-u['settings'].get('lead',100))*.001
        raw=-10.*np.log10(h[:,1]/ref[:len(h),1])
        odd=h[:,3]+h[:,4]
        assert abs(raw[-1]-val(q,'excess_db'))<1e-10
        # The plotted samples are actual monitor records. Always include segment boundaries.
        keep=np.unique(np.r_[np.arange(0,len(x),10),np.searchsorted(x,[v['s1_mm'] for v in u['details']['analytic']]),len(x)-1])
        b.plot(x[keep],raw[keep],c=col,lw=1.15,ls=style)
        last=keep[x[keep]>=mm-30.]
        c.plot(x[last]-mm,100*odd[last],c=col,lw=1.1,ls=style)
        out.extend(dict(series='sampled_monitor',board=tag,s_mm=x[z],from_exit_mm=x[z]-mm,
            excess_db=raw[z],odd_power=odd[z],window_power=h[z,2],monitor_row=z,monitor_sha=q['monitor']) for z in keep)
        out.append(dict(series='endpoint',**q))
    a.legend(loc='lower left',bbox_to_anchor=(.01,.014),ncol=3,frameon=True,edgecolor='none',handlelength=2.1,columnspacing=1.,fontsize=7.4)
    a.set(xlabel='Arc length (mm)',ylabel='Height (µm)',xlim=(-3,215))
    a.set_ylim(bottom=a.get_ylim()[0]-.2*np.ptp(a.get_ylim()))
    b.set(xlabel='Arc length (mm)',ylabel='Loss (dB)',xlim=(-3,215))
    c.set(xlabel='Position from route end (mm)',ylabel='Power (% of input)',xlim=(-30.2,.25))
    for j,(k,col,symbol,lab) in enumerate([('segment_budget_db',C2,'s','v3 sum'),('same_mesh_segment_budget_db',C3,'^','M sum'),('total_db',INK,'o','M continuous')]):
        y=[val(x,k) for x in cases]
        d.plot(np.arange(3)+(j-1)*.15,y,ls='none',marker=symbol,c=col,mew=.5,mec='white',ms=5.1,label=lab)
    d.set_xticks(range(3),['O0','O1','O2'])
    d.set(xlim=(-.43,2.43),ylabel='Total loss (dB)')
    d.set_ylim(top=d.get_ylim()[1]+.19*np.ptp(d.get_ylim()))
    d.legend(loc='upper center',ncol=3,columnspacing=1.1,fontsize=7.05,handletextpad=.15,handlelength=.94,frameon=False)
    return fig,out
def population(rows):
    pairs={v['pair'] for v in rows}
    assert len(pairs)*2==len(rows) and {v['grid'] for v in rows}=={'M'}
    idx={(v['pair'],v['scope']):v for v in rows}
    ordered=sorted(pairs,key=lambda s:val(idx[s,'fund'],'F_minus_E_db'))
    fig=plt.figure(figsize=(7.1,5.8))
    s=fig.add_gridspec(2,2,height_ratios=[1.13,.87],left=.095,right=.977,bottom=.093,top=.947,wspace=.33,hspace=.485)
    A,Ba,C=fig.add_subplot(s[0,0]),fig.add_subplot(s[0,1]),fig.add_subplot(s[1,:])
    def approved(q):return flag(q['E_local_ok']) and flag(q['F_local_ok'])
    def mark(q):return ('x',C3) if q['status'] in ('UNRESOLVED','UNCONVERGED') else ('o',C0) if approved(q) else ('^',C1)
    for ax,label,scope in [(A,'(a)  Fundamental','fund'),(Ba,'(b)  Three-mode sum','guided')]:
        annotate(ax,label+'  (M, n = '+str(len(pairs))+')')
        values=[val(idx[p,scope],k) for p in ordered for k in ('E_db','F_db')]
        upper=max(values)*1.08;lower=min(min(values),0)-upper*.03
        ax.plot([lower,upper],[lower,upper],ls=':',color='#798492',lw=.95)
        for key in ordered:
            q=idx[key,scope];m,col=mark(q)
            ax.plot(val(q,'E_db'),val(q,'F_db'),ls='none',marker=m,color=col,ms=4.6,mfc=col if m=='o' else 'none',mew=.8,alpha=.84)
        ax.set(xlim=(lower,upper),ylim=(lower,upper),xlabel='E excess loss (dB)',ylabel='F excess loss (dB)')
    A.legend(handles=[Line2D([],[],ls='none',marker=m,mfc=c if m=='o' else 'none',c=c,ms=4.,label=t)
              for m,c,t in [('o',C0,'Both locally feasible'),('^',C1,'Local constraint failed'),('x',C3,'Readout flagged')]],
              loc='lower right',fontsize=6.8,frameon=True,edgecolor='none',framealpha=.8,handletextpad=.27,handlelength=1.)
    annotate(C,'(c)  Matched-pose contrasts in ascending order of the fundamental contrast')
    C.axhspan(-.005,.005,fc='#E2E8EF',zorder=-1)
    C.axhline(0,color='#8C989F',lw=.65)
    for i,key in enumerate(ordered,1):
        a=val(idx[key,'fund'],'F_minus_E_db');b=val(idx[key,'guided'],'F_minus_E_db')
        C.vlines(i,min(a,b),max(a,b),color='#BCC5CB',lw=.8)
    for scope,col,marker,lab in [('fund',INK,'o','Fundamental'),('guided',C2,'s','Three-mode sum')]:
        C.plot(range(1,len(ordered)+1),[val(idx[k,scope],'F_minus_E_db') for k in ordered],
            ls='none',c=col,marker=marker,label=lab,mew=.35,mec='white',ms=4.45)
    C.set(xlabel='Pair rank',ylabel='F minus E (dB)',xlim=(.4,len(ordered)+.6))
    if len(ordered)<16:C.set_xticks(range(1,len(ordered)+1))
    C.legend(loc='upper left',frameon=True,edgecolor='none',ncol=2,fontsize=7.25,handlelength=.9)
    return fig,[dict(pair_rank=i,**idx[key,t]) for i,key in enumerate(ordered,1) for t in ('fund','guided')]
def locked(rows):
    key=lambda q:(q['board'],int(q['route_id']),q['tier'])
    identities=sorted(set(map(key,rows)))
    lookup={(key(q),q['scope']):q for q in rows}
    assert len(identities)*2==len(rows) and all(flag(q['after_both_locks']) for q in rows)
    fig,axes=plt.subplots(1,2,figsize=(7.1,2.5+.185*len(identities)))
    fig.subplots_adjust(left=.165,right=.983,bottom=.14 if len(identities)<13 else .1,top=.83 if len(identities)<13 else .88,wspace=.22)
    y=np.arange(len(identities))
    for i,scope in enumerate(['fund','guided']):
        ax=axes[i]
        ax.set_yticks(y)
        ax.set_ylim(len(y)-.45,-.57)
        ax.set_yticklabels([f'{k[0]}  {k[1]}  {k[2]}' for k in identities] if i==0 else [])
        ax.axvspan(-.005,.005,fc='#E8EEF3',zorder=-1)
        ax.axvline(0,ls=':',lw=.7,c=INK)
        ax.set_axisbelow(True);ax.grid(axis='y',lw=.42,c='#DDE3E9')
        ax.set_xlabel('Prediction minus observation (dB)')
        annotate(ax,['(a)  Fundamental','(b)  Three-mode sum'][i])
        for j,(field,lab,mark,col) in enumerate([('v3_budget_error_db','v3 sum','^','#7B8594'),('fixed_error_db','Fixed reference','s',C1),('variable_error_db','Variable reference','o',C0)]):
            points=[(val(lookup[k,scope],field),r) for r,k in enumerate(identities) if val(lookup[k,scope],field) is not None]
            if not points:continue
            ax.scatter([v for v,r in points],[r+(j-1)*.15 for v,r in points],marker=mark,c=col,s=20,label=lab,lw=.45,edgecolors='white',zorder=3)
        ax.margins(x=.09)
    handles,labs=axes[0].get_legend_handles_labels()
    fig.legend(handles,labs,loc='upper center',ncol=3,frameon=False,handlelength=1.4,handletextpad=.24,columnspacing=1.75,bbox_to_anchor=(.57,.997))
    return fig,rows
def main():
    d=Path.cwd()
    q=load(d/'input.json')
    assert d.is_relative_to(R/q['folder']) and q['table_sha256']==sha(d/'source.csv')
    rows=read(d/'source.csv')
    assert len(rows)==q['source_records']
    name=q['base']
    fig,x={'pilot':pilot,'pressure':pressure,'native610':fignative610,'population':population,'locked':locked}[q['style']](rows)
    table(d/(name+'_data.csv'),x);export(fig,d,name)
    save(d/'verified.json',dict(rows=len(rows),drawing_rows=len(x),plan=sha(d/'input.json'),source_sha256=sha(d/'source.csv'),
         native_table=sha(d/(name+'_data.csv')),figure=name,script=sha(Path(__file__))))
if __name__=='__main__':main()
