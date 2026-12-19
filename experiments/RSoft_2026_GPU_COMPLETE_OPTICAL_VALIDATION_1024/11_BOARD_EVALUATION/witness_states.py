"""Batch complete isolated histories at all selected real contact locations, preserving complex launch and three-mode readout."""
from board_base import *
from states import Engine
from sem_forward import root
from spatial import derive
from collections import defaultdict,OrderedDict
import contact_integral as ci
import numpy as np
from numpy.linalg import norm
import time,gc
N=1024
def geometry(tag):
    d=JOB/f'geo_{tag}'
    with np.load(d/'contacts.npz')as z,np.load(JOB/f'class_{tag}/classes.npz')as A:
        selectors=A['nearest_witness_index'];source,receiver=np.where(np.triu(selectors>=0,1))
        anchors=selectors[source,receiver];m=z['arc_mm'];c=z['index'][anchors]
        i,j=c.T
        assert np.all(m[i,0]==source+1) and np.all(m[j,0]==receiver+1)
        L=m[:,15]*1000;P=m[:,3:6]*1000;T=m[:,9:12];K=m[:,12:15]
        R=1000./np.maximum(ci.norm(K),1e-21);D=K*(R*.001)[:,None]
        def station(idx,pt):
            q=pt-P[idx]
            d=R[idx]*np.arctan2(ci.dot(q,T[idx]),R[idx]-ci.dot(q,D[idx]))
            x,_=ci.positions(P[idx],T[idx],D[idx],R[idx],d)
            assert d.min()>-.0001 and max(d-L[idx])<.0001 and max(ci.norm(x-pt))<.0001
            return np.clip(d,0.,L[idx])
        sa=station(i,z['witness_a_mm'][anchors]*1000.)
        sb=station(j,z['witness_b_mm'][anchors]*1000.)
        parallel=z['sense'][anchors];take=np.flatnonzero(parallel!=0)
        a,b=i[take],j[take];m0=parallel[take]
        off=ci.dot(P[b]-P[a],T[a]);span=off+m0*L[b]
        lo=np.maximum(0.,np.minimum(off,span));hi=np.minimum(L[a],np.maximum(off,span))
        assert np.max(abs(hi-lo-z['overlap_mm'][anchors[take]]*1e3))<1.e-4
        sa[take]=.5*(lo+hi);sb[take]=m0*(sa[take]-off)
        x,_=ci.positions(P[i],T[i],D[i],R[i],sa);y,_=ci.positions(P[j],T[j],D[j],R[j],sb)
        gap=ci.norm(x-y)
        assert np.max(abs(gap-z['upper_um'][anchors]))<1.e-4
        length=z['length_um'];s=sa+z['arc_offset_mm'][i]*1.e3;t=sb+z['arc_offset_mm'][j]*1.e3
        h=len(s);q=np.arange(h)
        def both(v):return np.r_[v,v]
        return dict(source=np.r_[source,receiver].astype(np.int32)+1,receiver=np.r_[receiver,source].astype(np.int32)+1,
           station_um=np.r_[s,t],reverse_index0=np.r_[q+h,q].astype(np.int32),route_length_um=length,anchor_index0=both(anchors),
           gap_um=both(gap),contact_class=both(A['principal_class'][source,receiver]),class_names=A['class_names'],
           angle_deg=both(z['angle_deg'][anchors]),sense=both(parallel),flat_overlap_um=both(z['overlap_mm'][anchors])*1.e3,
           xyz_mm=np.vstack([x,y])*.001)
def validation(tag,dim):
    d=JOB/f'states{dim}'
    records=[r for r in cread(JOB/'sections/events.csv')if r['board']==tag]
    with np.load(d/'states.npz')as z:
        levels=z['levels'];h=np.flatnonzero(levels==f'h{dim}w').item()
        ip={u:i for i,u in enumerate(z['prefix_keys'])};it={u:i for i,u in enumerate(z['suffix_keys'])}
        pf=z['incident'][:,h];ts=z['post_transfer'][:,h]
    a=np.array([int(r['source'])for r in records])
    b=np.array([int(r['receiver'])for r in records])
    s=np.array([float(r['source_entry_mm'])*1.e3 for r in records])
    t=np.array([float(r['receiver_entry_mm'])*1.e3+float(r['length_um'])for r in records])
    f=np.array([pf[ip[r['prefix_key']]]for r in records])
    T=np.array([ts[it[r['suffix_key']]]for r in records])
    assert len(a)>0
    return records,np.r_[a,b],np.r_[s,t],f,T
def build_routes(tag,starts,positions,raw):
    order=np.argsort(starts,kind='stable')
    bounds=np.r_[0,np.cumsum(np.bincount(starts,minlength=N))]
    assert len(bounds)==N+1 and bounds[-1]==len(starts)
    routes=load(tag);fingerprints=[];steps=[];count=[];max_dev=0.
    for i,row in enumerate(routes):
        data=derive(row['parts'])
        seq=[(100.,0.,0.),*(tuple(a)for a in data['sequence']),(100.,0.,0.)]
        offsets=np.r_[0.,np.cumsum([a[0]for a in seq])]
        ids=order[bounds[i]:bounds[i+1]]
        assert len(ids)>0
        d=positions[ids]+100.
        err=max(abs(offsets[-1]-200.-raw['route_length_um'][i]),max(d-offsets[-2]),max(100.-d))
        max_dev=max(max_dev,err)
        assert max_dev<.0002,(i,max_dev)
        d=np.clip(d,100.,offsets[-2])
        bins=1+np.searchsorted(offsets[2:-2],d,side='right')
        path=[]
        for j,(L,x,y) in enumerate(seq):
            sl=bins==j
            t=np.clip(d[sl]-offsets[j],0.,L)
            path.append((i,L,x,y,ids[sl],t))
        assert sum(len(r[4])for r in path)==len(ids)
        steps.append(path);count.append(len(ids));fingerprints.append(archive_id(tag,row))
    return steps,np.array(fingerprints),max_dev
class Trajectory:
    def __init__(self,dim,steps):
        self.e=Engine(dim);self.z=self.e.z;self.steps=steps
        self.cache=OrderedDict();self.proj={};self.check=0.;self.gain=0.;self.loaded=0
        self.depth=max(map(len,steps));self.width=self.z.n**2
    def factors(self,key):
        if key not in self.cache:
            w,V,W=self.z.get(key)
            self.cache[key]=(root(w,self.z.B),V,W)
            self.loaded+=1
            if len(self.cache)>6:self.cache.popitem(last=False)
        self.cache.move_to_end(key)
        return self.cache[key]
    def execute(self,n,source):
        z=self.z;m=self.width;t0=time.perf_counter()
        if source:
            current=np.broadcast_to(z.start,(N,m)).astype(complex).copy()
            out=np.empty((n,3),complex)
        else:
            current=np.broadcast_to(z.modes,(N,3,m)).astype(complex).copy()
            out=np.empty((n,3,3),complex)
        marked=np.zeros(n,bool);batch=18 if source else 7
        for dep in range(self.depth):
            groups=defaultdict(list)
            for path in self.steps:
                if dep>=len(path):continue
                r=path[dep if source else -dep-1]
                key,(a,b)=z.transform(r[2],r[3])
                groups[key].append((r,a,b))
            for key,records in sorted(groups.items(),key=lambda it:-len(it[1])):
                w,V,W=self.factors(key)
                for start in range(0,len(records),batch):
                    bunch=records[start:start+batch];B=len(bunch);idx=[r[0]for r,_,_ in bunch]
                    assert len(set(idx))==B
                    lengths=np.array([r[1] for r,_,_ in bunch])
                    phase=np.exp(1j*lengths[:,None]*w)
                    if source:
                        init=np.stack([current[r[0],a] for r,a,b in bunch])
                        coef=W@init.T
                        final=(V@(phase.T*coef)).T
                    else:
                        init=np.vstack([current[r[0]][:,a]for r,a,b in bunch])
                        coef=(init@V).reshape(B,3,m)
                        final=((phase[:,None,:]*coef).reshape(-1,m)@W).reshape(B,3,m)
                    prior=np.sum(abs(init.reshape(-1,m))**2,axis=1)
                    after=np.sum(abs(final.reshape(-1,m))**2,axis=1)
                    self.gain=max(self.gain,float(max(after-prior)));assert self.gain<1.e-7
                    for u,(r,a,b)in enumerate(bunch):
                        i,L,x,y,node,dist=r
                        current[i]=final[u,b] if source else final[u][:,b]
                        if not len(node):continue
                        assert not np.any(marked[node]);marked[node]=True
                        token=(key,x<0,y<0,abs(x)<abs(y))
                        if token not in self.proj:
                            self.proj[token]=(z.modes[:,a]@V,W@z.modes.T[a,:])
                        F,H=self.proj[token]
                        if source:table=(F*coef[:,u]).T
                        else:table=(coef[u].T[:,:,None]*H[:,None,:]).reshape(m,9)
                        at=dist if source else L-dist
                        for j in range(0,len(node),96):
                            sl=slice(j,j+96)
                            value=np.exp(1j*at[sl,None]*w[None,:])@table
                            out[node[sl]]=value if source else value.reshape(-1,3,3)
            if not dep%10 or dep==self.depth-1:
                print('src' if source else 'readout',dep+1,'of',self.depth,'ops',self.loaded,'saved',int(marked.sum()),'elapsed',round(time.perf_counter()-t0,2),flush=True)
        assert marked.all() and np.isfinite(out).all()
        return (out,current@z.modes.T) if source else (out,current@z.start)
def summarize(tag,dim,raw,f,R):
    i=raw['source']-1;j=raw['receiver']-1;reverse=raw['reverse_index0']
    assert np.all(i[reverse]==j)and np.all(j[reverse]==i)
    power=abs(f)**2;guided=power.sum(axis=1);fraction=power[:,1:].sum(axis=1)/guided
    Rr=R[reverse]
    through0=np.sum(abs(Rr[:,:,0])**2,axis=1)
    through1=norm(Rr[:,:,1:],2,axis=(1,2))**2
    distance=(raw['station_um']+raw['route_length_um'][j]-raw['station_um'][reverse])*.001
    assert distance.min()>=-1.e-8
    with np.load(JOB/f'sem_press_{tag}/stress.npz')as z:
        valid=z['stress_mask'][i,j]
        fund=z['fund_upper'][i,j];odd=z['odd_upper'][i,j]
        assert np.all(np.isfinite(odd)==valid) and np.all(np.isfinite(fund)==valid)
    mixtures={'fixed_one_percent_near':.99*fund+.01*odd,
      'frozen_odd_fraction':(1.-fraction)*fund+fraction*odd,
      'frozen_launch_power':power[:,0]*fund+power[:,1:].sum(axis=1)*odd,
      'frozen_launch_plus_tail':10.**(-.005*distance/10.)*(through0*power[:,0]*fund+through1*power[:,1:].sum(axis=1)*odd)}
    rows=[];channels=[];bonus={}
    angle=raw['angle_deg'];admissible=(angle<90.-1.e-7)
    for key,v in mixtures.items():
        assert np.all(np.isnan(v[~valid])) and np.min(v[valid])>0.
        bonus[key]=v
        for scope,mask in [('nearest_non_crossing',valid),('acute_tangent_only',valid&admissible)]:
            ids=np.flatnonzero(mask);pk=ids[np.argmax(v[ids])]
            s=np.bincount(j[mask],weights=v[mask],minlength=N);counts=np.bincount(j[mask],minlength=N)
            have=counts>0
            x=np.where(have,s,np.nan)
            ord0=np.lexsort((-v[ids],j[ids]));xid=ids[ord0]
            unique,first=np.unique(j[xid],return_index=True)
            dom=np.full(N,-1,dtype=int);dom[unique]=xid[first]
            assert np.array_equal(dom>=0,have)
            k=int(np.nanargmax(x));a=dom[k]
            active=s[have];qu=np.quantile(active,[.5,.95,.99])
            rows.append(dict(board=tag,level=f'h{dim}w',scenario=key,scope=scope,covered_pairs=int(mask.sum()),
                covered_receivers=int(have.sum()),omitted_pairs=N*(N-1)-int(mask.sum()),
                pair_source=int(i[pk]+1),pair_receiver=int(j[pk]+1),pair_peak_db=db(v[pk]),pair_mean_db=db(np.mean(v[mask])),
                peak_receiver=k+1,peak_main=int(i[a]+1),peak_main_odd_fraction=fraction[a],
                peak_main_share=v[a]/x[k],peak_main_angle_deg=angle[a],peak_rx_db=db(x[k]),
                mean_rx_db=db(active.mean()),median_rx_db=db(qu[0]),p95_rx_db=db(qu[1]),p99_rx_db=db(qu[2]),
                receivers_ge_minus70=int((s>=1e-7).sum()),receivers_ge_minus60=int((s>=1e-6).sum()),
                strict_bound=False,absolute_valid=False))
            for k in range(N):
                a=dom[k]
                channels.append(dict(board=tag,level=f'h{dim}w',scenario=key,scope=scope,receiver=k+1,sources=int(counts[k]),
                    pressure_power=x[k],pressure_db=db(x[k]),dominant_source=int(i[a]+1)if a>=0 else None,
                    dominant_odd_fraction=fraction[a]if a>=0 else None,dominant_share=v[a]/x[k]if a>=0 else None))
    stats=[]
    for label,mask in [('all_witnesses',np.ones(len(i),bool)),('non_crossing',valid),('acute',valid&admissible)]:
        for group in [-1,*np.unique(raw['contact_class'][mask])]:
            m=mask if group==-1 else mask&(raw['contact_class']==group)
            t=fraction[m];a=np.flatnonzero(m)[np.argmax(t)]
            stats.append(dict(board=tag,level=f'h{dim}w',scope=label,kind='all'if group==-1 else raw['class_names'][group],
              pairs=int(m.sum()),odd_min=t.min(),odd_mean=t.mean(),odd_median=np.median(t),odd_p95=np.quantile(t,.95),
              odd_p99=np.quantile(t,.99),odd_max=t.max(),odd_peak_src=i[a]+1,odd_peak_other=j[a]+1,
              odd_fraction_ge1pct=int((t>=.01).sum()),odd_fraction_ge10pct=int((t>=.1).sum())))
    cwrite('stress.csv',rows);cwrite('channels.csv',channels);cwrite('odd_by_class.csv',stats)
    return dict(frozen_fraction=fraction,stress_mask=valid,acute_mask=admissible,launch_guided=guided,
         receiver_readout_power0=through0,receiver_peak_odd_power=through1,path_mm=distance,**bonus)
def main(tag,dim):
    files=[Path(__file__),HERE/'board_base.py',HERE/'states.py',HERE/'sem_pressure.py',SCRIPTS/'spatial.py',SCRIPTS/'sem_forward.py',
      SCRIPTS/'sem.py',Path(ci.__file__),BOARDS[tag],JOB/f'geo_{tag}/contacts.npz',JOB/f'class_{tag}/classes.npz',
      JOB/f'states{dim}/states.npz',JOB/'sections/events.csv',JOB/f'sem_press_{tag}/stress.npz']
    raw=geometry(tag)
    refs,a,s,fref,Tref=validation(tag,dim)
    steps,hashes,dev=build_routes(tag,np.r_[raw['source'],a]-1,np.r_[raw['station_um'],s],raw)
    obj=Trajectory(dim,steps);n=len(raw['source']);l=len(a)//2
    print('trajectory',tag,dim,'stations',n,'verification sites',l,flush=True)
    f,last=obj.execute(n+2*l,True);R,rev=obj.execute(n+2*l,False)
    err0=norm(last-rev,axis=1);err1=norm(f[n:n+l]-fref,axis=1);err2=norm((R[n+l:]-Tref).reshape(l,-1),axis=1)
    print('checks',max(err0),max(err1),max(err2),flush=True)
    assert max(max(err0),max(err1),max(err2))<1.e-7
    assert norm(f,axis=1).max()<1.00001 and norm(R,2,axis=(1,2)).max()<1.00001
    f=f[:n];R=R[:n]
    cwrite('anchor_replay.csv',[dict(board=tag,event=r['event'],source=r['source'],receiver=r['receiver'],
             input_error=err1[i],readout_error=err2[i])for i,r in enumerate(refs)])
    extra=summarize(tag,dim,raw,f,R)
    np.savez_compressed('complex_states.npz',**raw,**extra,route_signatures=hashes,level=f'h{dim}w',mode_order=np.array(['0','X','Y']),
        launch=f,own_tail=R,receiver_tail_row0=raw['reverse_index0'],isolated_end_amplitudes=last)
    cwrite('operators.csv',obj.e.log.values());cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(board=tag,level=f'h{dim}w',directed_stations=n,anchor_events=l,input_error=max(err1),
        suffix_error=max(err2),end_closure_error=max(err0),max_step_gain=obj.gain,operators=len(obj.e.log),station_roundoff_um=dev,
        isolated='same transported Galerkin modes as states, actual isolated prefix and isolated receiver tail across every chosen station',
        quadrature='closest certified witness, midpoint for a finite exactly parallel interval, one station per directed pair',
        interpretation='Frozen incident fractions and optimistic receiver orientation in scalar stress only. No radiative interactions, no mutual back-action.',
        opposite='Source and readout are in each route own orientation. Acute-only secondary screen excludes reverse tangents.',
        far_sources='not assigned modes or power',crossing_pairs='isolated leads sampled, crossing transfer excluded',
        validity='not an upper bound or complete pair transfer',absolute_valid=False))
if __name__=='__main__':main(sys.argv[1],int(sys.argv[2]))
