"""Allow the three local scalar modal coefficients to evolve along real bends.
The tail is the full linear isolated-guide readout on the radiating basis.
Only the inter-guide perturbation is restricted to local guided components.
"""
from board_base import *
from angular_geometry import FRAME,TARGET,loadsite
from angular_basis import MODE
from states import Engine
from sem_forward import root
from history_xt import table,mag
from collections import defaultdict
import numpy as np
import time
LEAD=(100.,0.,0.)
def sequence(r,back):
    L=sum(v[0] for v in r['sequence'])
    seq=[tuple(v) for v in r['sequence']]
    if back:seq=[(p,-x,y) for p,x,y in reversed(seq)]
    return L,[LEAD,*seq,LEAD]
def evaluate_positions(s,w,W):
    v=[]
    for i in range(0,len(s),96):
        phi=np.exp(1j*s[i:i+96,None]*w[None,:])
        v.append(phi@W.reshape(len(w),-1))
    return np.vstack(v).reshape((len(s),)+W.shape[1:])
def propagate(engine,route,values,role):
    z=engine.z
    total,seq=sequence(route,role=='back')
    s=(total-values if role=='back' else values)+100.
    offsets=np.r_[0.,np.cumsum([v[0] for v in seq])]
    which=np.searchsorted(offsets[1:-1],s,side='right')
    assert min(which)>0 and max(which)<len(seq)-1
    if role=='source':
        prefix=z.start.astype(complex)
        result=np.empty((len(s),3),complex)
        order=range(max(which)+1)
    else:
        suffix=z.modes.astype(complex)
        result=np.empty((len(s),3,3),complex)
        order=range(len(seq)-1,min(which)-1,-1)
    for j in order:
        L,kx,ky=seq[j]
        key,(a,b)=z.transform(kx,ky)
        spectrum,V,W=z.get(key)
        w=root(spectrum,z.B)
        phase=np.exp(1j*w*L)
        selected=which==j
        if role=='source':
            core=W@prefix[a]
            if selected.any():
                projection=((z.modes@V[b,:])*core[None,:]).T
                result[selected]=evaluate_positions(s[selected]-offsets[j],w,projection)
            prefix=(V@(phase*core))[b]
        else:
            U=suffix@V[b,:]
            if selected.any():
                core=W@z.modes.T[a,:]
                coeff=U.T[:,:,None]*core[:,None,:]
                result[selected]=evaluate_positions(offsets[j+1]-s[selected],w,coeff)
            suffix=((U*phase[None,:])@W)[:,b]
    size=np.linalg.norm(result,axis=1) if role=='source' else np.linalg.norm(result,2,axis=(1,2))
    assert np.max(size)<1.00001
    return result
def intervals():
    files=[Path(__file__),HERE/'states.py',HERE/'angular_geometry.py',SCRIPTS/'sem.py',SCRIPTS/'sem_forward.py',
         TARGET/'routes_analytic.json',FRAME/'sites.json',FRAME/'history.npz',MODE]
    routes=jread(TARGET/'routes_analytic.json')
    events={e['site']:e for e in jread(FRAME/'sites.json')}
    records=[];traces=defaultdict(list)
    for m in ('M','F','U'):
        raw=JOB/f'angle_{m}_slow/operators.npz';files.append(raw)
        z=table(raw)
        for sid,e in events.items():
            if e['source'] not in (530,396):continue
            src,dst=loadsite(e,routes)
            for which in ('receiver','source'):
                k=sid+'_'+which
                mid=z[k+'_mid_um']
                if which=='receiver':
                    t=mid;s=src.nearest(dst.at(mid)[0])
                else:
                    s=mid;t=dst.nearest(src.at(mid)[0])
                for dest in (('out',) if e['source']==530 else ('back',)):
                    key=k+'_'+dest+'180'
                    op=z[key+'_increments']*1j
                    assert np.max(abs(op.sum(axis=0)-z[key]))<1e-10
                    records.append((sid,m,which,dest,s,t,op))
                    traces[sid,'source'].extend(s);traces[sid,dest].extend(t)
    return files,routes,events,records,traces
def main(n):
    paths,routes,events,records,traces=intervals()
    e=Engine(n);z=e.z
    data=table(MODE);beta=data['beta'];state=table(FRAME/'history.npz')
    level=f'h{n}w'
    profiles={};stats=[];archive={}
    for (sid,role),vals in traces.items():
        item=events[sid];head=role=='source'
        route=routes[item['board']][str(item['source' if head else 'receiver'])]
        center=item['source_s_um' if head else 'receiver_s_um']
        points=np.unique(np.r_[vals,center]);peak=np.searchsorted(points,center)
        current=propagate(e,route,points,role)
        ref=state[sid+'_'+level+'_'+{'source':'f','out':'forward','back':'back'}[role]]
        gap=np.linalg.norm(current[peak]-ref)
        assert gap<1.e-7,(sid,role,gap)
        archive[sid+'_'+role+'_stations_um']=points
        archive[sid+'_'+role+'_raw']=current
        sig=1. if role=='out' else -1.
        phase=np.exp(1j*sig*(points[:,None]-center)*(beta[None,:]-z.B))
        profile=current*(phase if head else phase[:,None,:])
        archive[sid+'_'+role+'_demodulated']=profile
        profiles[sid,role]=points,profile
        row=dict(site=sid,level=level,channel=route['id'],axis=role,samples=len(points),
            center_replay_error=gap,demodulated_peak_change=np.max(np.linalg.norm((profile-ref).reshape(len(profile),-1),axis=1)))
        if head:
            frac=np.sum(abs(current[:,1:])**2,axis=1)/np.sum(abs(current)**2,axis=1)
            row.update(odd_min=frac.min(),odd_max=frac.max(),odd_reference=frac[peak])
        stats.append(row)
        print(sid,role,len(points),'reference error',gap,flush=True)
    rows=[]
    for sid,m,which,dest,s,t,op in records:
        def sample(role,p):
            knots,H=profiles[sid,role]
            idx=np.searchsorted(knots,p)
            assert np.max(abs(knots[idx]-p))<1.e-6
            return H[idx]
        f=sample('source',s);R=sample(dest,t)
        item=events[sid];path=float(item['path_'+dest+'_mm']);att=10**(-.005*path/20)
        phase=np.exp(1j*z.B*(1000.*path+200.))
        f0=state[sid+'_'+level+'_f'];R0=state[sid+'_'+level+('_forward' if dest=='out' else '_back')]
        mask=np.array([[1.,0.,0.],[0.,1.,1.],[0.,1.,1.]])
        for block,T in [('all',op),('same_family',op*mask),('odd_only',op*mask*np.array([0.,1.,1.]))]:
            for src_hist,rx_hist in [(1,1),(1,0),(0,1),(0,0)]:
                launch=f if src_hist else np.broadcast_to(f0,f.shape)
                tail=R if rx_hist else np.broadcast_to(R0,R.shape)
                v=np.einsum('kij,kj->ki',T,launch)
                y=np.einsum('kij,kj->ki',tail,v)*att*phase
                k=f'{sid}_{m}_{which}_{dest}_{block}_{src_hist}{rx_hist}'
                archive[k]=y.sum(axis=0)
                if m=='U' and src_hist and rx_hist and block=='all':archive[k+'_increments']=y
                rows.append(dict(site=sid,source=item['source'],receiver=item['receiver'],level=level,mesh=m,
                   integration_core=which,destination=dest,block=block,propagating_launch=bool(src_hist),
                   propagating_tail=bool(rx_hist),n_panels=len(y),key=k,raw_db=db(mag(archive[k])),
                   sum_panel_norms_db=db(np.linalg.norm(y,axis=1).sum()**2),raw_power=mag(archive[k]),absolute_valid=False))
    cwrite('history.csv',rows);cwrite('samples.csv',stats);cwrite('operator_sources.csv',e.log.values());cwrite('sources.csv',manifest(paths))
    np.savez_compressed('fields.npz',**archive)
    jwrite('checks.json',dict(level=level,n_rows=len(rows),largest_anchor_error=max(x['center_replay_error'] for x in stats),
      sampling='isolated scalar lead and tail on the full transverse basis, sampled at each local quadrature-panel center',
      omitted='incident radiation in the overlap kernel, feedback from neighbours, backward reflection and independent numerical background',
      absolute_valid=False))
if __name__=='__main__':main(int(sys.argv[1]))
