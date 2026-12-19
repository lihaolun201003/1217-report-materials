"""Locate separate nearest-distance valleys and partition each chart at a common projected arclength.
The reported interference is within one source and one receiving port. The sum preserves the saved total field.
"""
from board_base import *
from node_history import parent,FIRST
from trace_operator import get,dot,gate,T,CONFIG
from history_xt import table
from numpy.linalg import norm
from numpy.polynomial.legendre import leggauss,legvander
import numpy as np,time
def job(tag,k):
    p=f'nodes_{tag}_{k}_28'
    m=jread(JOB/f'trace_{tag}_{k}/checks.json')['quadrature_stations']
    return (f'contacts2_{tag}_{k}','node_contacts_v2.py',[tag,k],['checks.json','extrema.csv','cuts.csv','groups.csv','summary.csv',
        'fields.npz','sources.csv','branches.csv','interference.csv'],dict(lane='num',group='board_true_core',limit=3,ram=round(379.+m*.00072),
            deps=['board_'+p]+([]if (tag,k)==('O2','C')else['board_contacts2_O2_C']),
            timeout=14400,priority=(12.065 if (tag,k)==('O2','C')else (12.39 if tag in FIRST else 19.49))+.002*'CMF'.index(k)))
def project(C,q,i,x,guess):
    s=q['source'][i];r=q['receiver'][i]
    y,d,out,err,A,B=C.project(s,r,x,guess)
    assert not np.any(out)and max(abs(err))<.002
    v=A[0]-B[0];f=dot(v,A[1])
    rate=dot(A[1],B[1])/(1.-dot(v,B[2]))
    assert min(rate)>.68
    return y,d,f,rate
def roots(C,q,z,head,tag):
    # Require a sign change of the distance derivative. Ignore the zero run on exact coextensive straights.
    s0=q['station_um'];r=q['reverse_row0'];t0=s0[r]
    F=np.empty(len(z))
    for a in range(0,len(z),16000):
        sl=slice(a,a+16000);ii=z['local_row0'][sl]
        A=C.state(q['source'][ii],z['s_um'][sl]);B=C.state(q['receiver'][ii],z['t_um'][sl])
        F[sl]=dot(A[0]-B[0],A[1])
    brackets=[]
    n=len(s0)
    for i in range(n):
        ix=np.arange(head[i],head[i+1]);g=F[ix];use=ix[abs(g)>1.e-6]
        for u,v in zip(use[:-1],use[1:]):
            if F[u]*F[v]>=0.:continue
            flat=bool(np.any(z['co_middle'][u:v+1]));valley=bool(F[u]<0.)
            brackets.append((i,u,v,valley,flat))
    if not brackets:return [[]for i in range(n)],[]
    b=np.asarray(brackets,dtype=int);i,l,h,minimum,flat=b.T
    lo=z['s_um'][l].copy();hi=z['s_um'][h].copy()
    g=(z['t_um'][h]+z['t_um'][l])*.5
    mask=flat.astype(bool)&minimum.astype(bool)&(lo<s0[i])&(s0[i]<hi)
    hi[mask]=s0[i[mask]];lo[mask]=s0[i[mask]]
    for step in range(35):
        x=(lo+hi)*.5;y,d,v,_=project(C,q,i,x,g)
        left=(v<0.)==minimum
        lo=np.where(left,x,lo);hi=np.where(left,hi,x);g=y
    x=.5*(lo+hi);y,d,v,_=project(C,q,i,x,g)
    out=[];group=[[]for j in range(n)]
    for j,row in enumerate(i):
        record=dict(board=tag,source=q['source'][row],receiver=q['receiver'][row],trace_row0=row,minimum=bool(minimum[j]),
            flat=bool(mask[j]),s_um=x[j],t_um=y[j],s_minus_anchor_um=x[j]-s0[row],t_minus_anchor_um=y[j]-t0[row],
            zeta_um=.5*(x[j]-s0[row]+y[j]-t0[row]),distance_um=d[j],tangential_residual_um=abs(v[j]),
            near_100=bool(d[j]<=100.0001),absolute_valid=False)
        group[row].append(record);out.append(record)
    return group,out
def valleys(events):
    selected=[r for r in events if r['minimum'] and r['near_100']]
    cuts=[]
    for l,r in zip(selected,selected[1:]):
        middle=[q for q in events if not q['minimum']and l['zeta_um']<q['zeta_um']<r['zeta_um']]
        if not middle:continue
        peak=max(middle,key=lambda q:q['distance_um'])
        contrast=peak['distance_um']-max(l['distance_um'],r['distance_um'])
        if contrast<.001:continue
        width=.20*min(peak['zeta_um']-l['zeta_um'],r['zeta_um']-peak['zeta_um'])
        cuts.append(dict(left_zeta_um=l['zeta_um'],right_zeta_um=r['zeta_um'],left_gap_um=l['distance_um'],right_gap_um=r['distance_um'],
            zeta_um=peak['zeta_um'],saddle_um=peak['distance_um'],prominence_um=contrast,step_um=min(100.,width),
            raw_s_um=peak['s_um'],raw_t_um=peak['t_um']))
    return selected,cuts
def cross_check(C,q,i,u,v):
    """A straight common tangent allows a whole maximum plateau. Use the exact overlapping interval."""
    middle=.5*(u['zeta_um']+v['zeta_um'])
    span=0.;raw=abs(u['zeta_um']-v['zeta_um'])
    s=.5*(u['raw_s_um']+v['raw_t_um']);t=.5*(u['raw_t_um']+v['raw_s_um'])
    left=max(u['left_zeta_um'],v['left_zeta_um']);right=min(u['right_zeta_um'],v['right_zeta_um'])
    for step in (0.,.02,-.02):
        z=s+step;g=t+step
        A=C.state(q['source'][[i]],np.array([z]),True);B=C.state(q['receiver'][[i]],np.array([g]),True)
        if max(norm(A[2]),norm(B[2]))>1.e-12 or norm(A[1]-B[1])>1.e-9:continue
        delta=A[0]-B[0];D=norm(delta)
        if max(abs(dot(delta,A[1])[0]),abs(D-u['saddle_um']),abs(D-v['saddle_um']))>1.e-5:continue
        a,b=C.pack[A[4][0],2:4]-z;c,d=C.pack[B[4][0],2:4]-g
        lo=middle+step+max(a,c);hi=middle+step+min(b,d)
        if hi-lo<.001 or lo<=left or hi>=right:continue
        if min(u['zeta_um'],v['zeta_um'])<lo-.01 or max(u['zeta_um'],v['zeta_um'])>hi+.01:continue
        middle=.5*(lo+hi);span=hi-lo;break
    return middle,span,raw
def plans(C,q,events,tag,k):
    abstract=[valleys(x)for x in events];registry=[];toggles={};cuts=[]
    for i,(a,d)in enumerate(zip(q['source'],q['receiver'])):
        j=q['reverse_row0'][i];left,U=abstract[i];right,V=abstract[j]
        same=len(U)==len(V)
        paired=[cross_check(C,q,i,u,v)for u,v in zip(U,V)]
        maximum=max([x[2]for x in paired],default=0.)if same else None
        discrepancy=max([x[2]for x in paired if not x[1]],default=0.)if same else None
        matched=same and discrepancy<.005
        registry.append(dict(board=tag,mesh=k,source=a,receiver=d,trace_row0=i,own_minima=len(left),other_minima=len(right),
           own_saddles=len(U),other_saddles=len(V),max_saddle_coordinate_difference_um=maximum,paired=matched,
           max_unmatched_point_um=discrepancy,plateau_count=sum(p[1]>0. for p in paired),
           valleys_used=len(U)+1 if matched else 1,absolute_valid=False))
        if not matched:continue
        for h,(u,v)in enumerate(zip(U,V)):
            center,span,raw=paired[h]
            width=min(100.,.20*min(center-max(u['left_zeta_um'],v['left_zeta_um']),min(u['right_zeta_um'],v['right_zeta_um'])-center))
            for option in (-2,-1,0,1,2):
                target=center+option*width if abs(option)<=1 else center+np.sign(option)*(.45*span if span else 2.*width)
                cuts.append(dict(board=tag,mesh=k,source=a,receiver=d,trace_row0=i,cut_index=h,case=option,
                    **u,canonical_um=center,target_um=target,plateau_span_um=span,raw_discrepancy_um=raw,standard_step_um=width,absolute_valid=False))
            toggles[i,h]=width
    return registry,cuts
def fractions(tau,n):
    """Fractions of each weighted Gauss contribution retained up to local coordinate tau."""
    u,w=leggauss(n);B=legvander(u,n-1);P=legvander(tau,n)
    H=np.zeros((len(tau),n));H[:,0]=tau+1.
    h=np.arange(1,n);H[:,1:]=(P[:,h+1]-P[:,h-1])/(2.*h+1.)
    frac=(H*(np.arange(n)+.5))@B.T
    assert max(abs(frac@w-(tau+1.)))<1.e-12
    return frac
def resolve(C,q,t,head,cuts,pan,k):
    if not cuts:return {}
    i=np.array([row['trace_row0']for row in cuts]);zeta=np.array([row['target_um']for row in cuts])
    r=q['reverse_row0'];s0=q['station_um'][i];t0=q['station_um'][r[i]]
    x=np.empty_like(zeta);g=np.empty_like(x)
    for n,j in enumerate(i):
        sl=slice(head[j],head[j+1]);u=t['s_um'][sl];v=t['t_um'][sl]
        mid=.5*(u-s0[n]+v-t0[n]);assert min(np.diff(mid))>0.
        x[n]=np.interp(zeta[n],mid,u);g[n]=np.interp(zeta[n],mid,v)
    for trial in range(5):
        g,d,der,rate=project(C,q,i,x,g)
        error=(x-s0)+(g-t0)-2.*zeta
        if max(abs(error))<1.e-7:break
        x-=error/(1.+rate)
    assert max(abs(error))<1.e-5
    row=pan['local_row0'];bound=pan['source_um']+pan['panels_um']*.5
    key=2.**19*row+bound
    assert min(np.diff(key))>0.
    b=np.searchsorted(key,2.**19*i+x);assert np.array_equal(row[b],i)
    tau=2.*(x-pan['source_um'][b])/pan['panels_um'][b]
    assert max(abs(tau))<=1.00001
    n=CONFIG[k][0];coeff=fractions(tau,n)
    lookup={}
    for j,u in enumerate(cuts):
        m=b[j];index=pan['first_station0'][m]
        u.update(source_cut_um=x[j],receiver_cut_um=g[j],cut_gap_um=d[j],panel0=m,panel_span_um=pan['panels_um'][m],
            co_middle=bool(pan['co_middle'][m]),station0=index,tau=tau[j],common_coordinate_error_um=abs(.5*error[j]))
        f=coeff[j]if not pan['co_middle'][m]else None
        lookup[i[j],u['cut_index'],u['case']]=(index-head[i[j]],f)
    return lookup
def run(tag,k):
    start=time.perf_counter();s=JOB/f'nodes_{tag}_{k}_28';raw=JOB/parent(tag,k);p=JOB/f'traj_geom_{tag}'
    files=[Path(__file__),HERE/'node_history.py',HERE/'trace_geometry.py',HERE/'trace_operator.py',HERE/'board_base.py',
      s/'powers.npz',s/'history.npz',s/'task.json',s/'checks.json',raw/'nodes.npy',raw/'panels.npz',raw/'task.json',p/'curve.npz',p/'task.json']
    q,C=get(tag);base=table(s/'powers.npz');t=np.load(raw/'nodes.npy',mmap_mode='r',allow_pickle=False)
    head=base['head_row0'];assert np.array_equal(base['source'],q['source'])
    events,roots0=roots(C,q,t,head,tag);registry,cuts=plans(C,q,events,tag,k)
    coords=resolve(C,q,t,head,cuts,table(raw/'panels.npz'),k)
    print(tag,k,'events',len(roots0),'cuts',len(cuts),'elapsed',time.perf_counter()-start,flush=True)
    with np.load(s/'history.npz',allow_pickle=False)as w:
        f=w['incident'];R=w['receiver_suffix'];l=w['source_node_row0'];r=w['receiver_node_row0']
    b=base['beta'];B=base['carrier'];a=base['source'];d=base['receiver'];rev=base['reverse_row0'];s0=base['source_anchor_um'];t0=base['receiver_anchor_um']
    summaries=[];branches=[];fields=[];worst=0.;stream=[]
    for label,other in [('source',False),('receiver',True)]:
        for i in range(len(a)):
            z=rev[i]if other else i;sl=slice(head[z],head[z+1]);nodes=t[sl]
            U=-T(nodes['response_per_um']).conj()if other else nodes['response_per_um']
            L,H=(r[sl],l[sl])if other else(l[sl],r[sl])
            x,y=(nodes['t_um'],nodes['s_um'])if other else(nodes['s_um'],nodes['t_um'])
            u=x-s0[i];v=y-t0[i]
            f1=f[L]*np.exp(-1j*u[:,None]*(b-B));R1=R[H]*np.exp(1j*v[:,None]*(b-B))[:,None,:]
            path=base['path_mm'][i]+(u-v)*.001
            phase=np.exp(1j*B*(base['path_mm'][i]*1.e3+200.))
            weight=nodes['weight_um']*gate(nodes['gap_um'],180.)
            term=((R1@(U@f1[:,:,None]))[:,:,0])*(weight*phase*10**(-.005*path/20.))[:,None]
            total=term.sum(axis=0);ref=base[label+'_all'][i];err=norm(total-ref)
            worst=max(worst,err);assert err<1.e-12
            n=registry[z]['valleys_used']-1
            can_split=n>0 and all(coords[g,h,m][1]is not None for g in (z,rev[z])for h in range(n)for m in (-2,-1,0,1,2))
            stamp=dict(board=tag,mesh=k,chart=label,source=a[i],receiver=d[i],trace_row0=i,
                   n_detected=n+1,split_used=can_split,absolute_valid=False)
            if can_split:
                prefix=np.vstack([np.zeros(3,complex),np.cumsum(term,axis=0)])
                for m in (-2,-1,0,1,2):
                    P=[np.zeros(3,complex)]
                    for j in range(n):
                        lo,alpha=coords[z,j,m]
                        P.append(prefix[lo]+alpha@term[lo:lo+len(alpha)])
                    Y=np.diff(np.stack(P+[total]),axis=0);power=np.sum(abs(Y)**2,axis=1)
                    loc=[]
                    for h,t0p in enumerate(power):
                        row=dict(**stamp,case=m,group=h,power=t0p,db=db(t0p),field_row0=len(fields))
                        branches.append(row);fields.append(Y[h]);loc.append(len(fields)-1)
                    incoh=power.sum();contribution=norm(total)**2-incoh
                    if n==1:
                        inner=np.vdot(Y[0],Y[1]);product=norm(Y[0])*norm(Y[1]);alignment=abs(inner)/product if product else None
                        assert abs(2.*inner.real-contribution)<1.e-12
                    else:inner=None;alignment=None
                    stream.append(dict(**stamp,case=m,first_field_row0=loc[0],groups=len(loc),coherent_power=norm(total)**2,
                       incoherent_same_source=incoh,interference=contribution,coherent_db=db(norm(total)**2),incoherent_db=db(incoh),
                       interference_shift_db=db(norm(total)**2/incoh)if incoh else None,phase_between_deg=np.angle(inner,deg=True)if inner is not None else None,
                       alignment=alignment))
            summaries.append(dict(**stamp,post_db=db(norm(total)**2),replay_error=err,tapered_nodes=int((weight>0.).sum()),
                   term_norm_sum=float(norm(term,axis=1).sum()),amplitude_norm=norm(total),absolute_conditional=False))
    note=[dict(board=tag,mesh=k,status='No matching segmented contact in this board.',absolute_valid=False)]
    cwrite('summary.csv',summaries);cwrite('groups.csv',registry);cwrite('extrema.csv',roots0 or note);cwrite('cuts.csv',cuts or note)
    # Keep branch sum and individual field rows separate.
    cwrite('branches.csv',branches or note);cwrite('interference.csv',stream or note)
    np.savez_compressed('fields.npz',branches=np.array(fields))
    cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(board=tag,mesh=k,directed=len(a),minima=sum(r['minimum']for r in roots0),
        near_minima=sum(r['minimum']and r['near_100']for r in roots0),saddles=len(cuts)//5,
        unmatched=sum(not r['paired']for r in registry),multi_detected=sum(r['valleys_used']>1 for r in registry),
        split_both=sum(r['split_used']for r in summaries if r['chart']=='source'),
        worst_replay_absolute=worst,largest_common_cut_mismatch_um=max((u['common_coordinate_error_um']for u in cuts),default=None),
        grouping='Stationary minima within 100.0001 um and saddle prominence >=0.001 um. Point maxima must match within 0.005 um. For a common straight maximum plateau, use its exact geometric midpoint after checking both derivatives and gaps.',
        phase='Track zeta, the mean of the two arc offsets. Integrate the Gauss polynomial up to each paired cut. Perturb by min(100 um, 20 percent of nearest saddle-to-valley spacing), then twice this amount or 45 percent of a common maximum plateau.',
        caveat='Valleys in a single retained connected interval, no physical bounds. Both quadrature charts use their own core volume.',
        elapsed_seconds=time.perf_counter()-start,absolute_valid=False))
if __name__=='__main__':run(sys.argv[1],sys.argv[2])
