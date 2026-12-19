"""Evaluate evolving, projected isolated launch and receiver fields at the actual angular quadrature nodes."""
from board_base import *
from angle_history import propagate,Engine
from trace_fields import CHOICES
from trace_operator import gate,T
from spatial import derive
from functools import lru_cache
import numpy as np
from numpy.linalg import norm
import time
def job(tag,k,level):
    name=f'evolve_{tag}_{k}_{level}'
    return (name,'trace_history.py',[tag,k,str(level)],
      ['checks.json','monitor.csv','summary.csv','fields.npz','trajectory.npz','operators.csv','sources.csv'],
      dict(lane='num',priority=19.51+.03*('MFU'.index(k))+.005*[28,24,32].index(level),group='board_evolving',limit=1,
          ram=920 if level==32 else 650,timeout=28800,deps=['board_curve_'+tag+'_'+k,'board_near_all_complete']))
def code(role,src,dst):return str(src)+'_'+str(dst)+'_'+role
def energy(x):return np.sum(abs(x)**2,axis=-1)
def use(A,v):return np.einsum('kij,kj->ki',A,v)
def power(x):return np.vdot(x,x).real
def decode(d):
    with np.load(d/'observables.npz',allow_pickle=False)as z:q={k:z[k]for k in z.files}
    with np.load(d/'increments.npz',allow_pickle=False)as z:
        q['trace']=z['profile'];q['raw']=z['raw_without_i'];q['full']=z['phase_weighted_per_um']
    q['h0']=[np.flatnonzero(q['trace'][:,0]==j)for j in range(len(q['source']))]
    q['centers']=np.array([[float(p['source_um']),float(p['receiver_um'])]for p in cread(d/'selected.csv')])
    return q
def view(q,j,core):
    own=core=='source';m=j if own else q['reverse_row0'][j];idx=q['h0'][m]
    trace=q['trace'][idx];u=q['full'][idx];w=q['raw'][idx]
    s,t=trace[:,2:4].T
    return (s,t,u,w,trace)if own else (t,s,-T(u).conj(),T(w).conj(),trace)
def model(tag,mesh,level):
    wall=time.perf_counter()
    D=JOB/f'curve_{tag}_{mesh}';q=decode(D);b=q['beta'];nr=len(q['source'])
    paths=[Path(__file__),HERE/'board_base.py',HERE/'angle_history.py',HERE/'states.py',HERE/'trace_fields.py',HERE/'trace_operator.py',
      SCRIPTS/'sem.py',SCRIPTS/'sem_forward.py',SCRIPTS/'spatial.py',BOARDS[tag],D/'observables.npz',D/'increments.npz',D/'task.json',D/'selected.csv']
    e=Engine(level);e.z.get=lru_cache(maxsize=5)(e.z.get);B=e.z.B
    inp=load(tag);routes={}
    for r in np.unique(q['source']):
        routes[r]=derive(inp[int(r)-1]['parts']);routes[r]['id']=int(r)
    anchor=None
    if level in (24,28):
        p=JOB/f'sresp_{tag}/powers.npz';paths.extend([p,p.parent/'task.json'])
        with np.load(p,allow_pickle=False)as f:
            idx=q['broad_row0'];assert np.array_equal(q['source'],f['source'][idx])
            anchor=(f[f'h{level}w_incident'][idx],f[f'h{level}w_receiver_suffix'][idx])
    rows=[];watch=[];waves={};traces={};checks=[];signature=[]
    mask=np.array([[1.,0.,0.],[0.,1.,1.],[0.,1.,1.]])
    for j,(source,receiver) in enumerate(zip(q['source'],q['receiver'])):
        parts={c:view(q,j,c)for c in ('source','receiver')}
        s0,t0=q['centers'][j]
        sites={};output=[]
        header=dict(board=tag,source=source,receiver=receiver,mesh=mesh,level=f'h{level}w')
        for r,name,center,nrow in ((source,'source',s0,0),(receiver,'out',t0,1)):
            positions=np.unique(np.concatenate([v[nrow]for v in parts.values()]+[np.array([center])]))
            flow=propagate(e,routes[r],positions,name)
            near=np.searchsorted(positions,center);ref=flow[near]
            err=None if anchor is None else norm(ref-anchor[nrow][j])
            if err is not None:assert err<1.e-7
            phase=np.exp((1j if nrow else -1j)*(positions-center)[:,None]*(b-B)[None,:])
            g=flow*(phase[:,None,:]if nrow else phase)
            peak=max(norm((g-ref).reshape(len(g),-1),axis=1))
            row=dict(**header,guide=r,role=name,node_count=len(positions),center_um=center,center_error=err,largest_demodulated_change=peak,
                 least_odd_fraction=None,largest_odd_fraction=None,anchor_odd_fraction=None)
            if not nrow:
                odd=energy(flow[:,1:])/energy(flow)
                row.update(least_odd_fraction=min(odd),largest_odd_fraction=max(odd),anchor_odd_fraction=odd[near])
            watch.append(row)
            name0=code(name,source,receiver)
            traces[name0+'_axis_um']=positions;traces[name0+'_carrier_removed']=flow;traces[name0+'_demodulated']=g
            sites[name]=(positions,g,flow,ref)
        def point(name,v):
            p,g,w,t=sites[name];index=np.searchsorted(p,v);assert np.array_equal(p[index],v)
            return g[index],w[index],np.broadcast_to(t,g[index].shape)
        for core,(s,t,U,W,T0)in parts.items():
            fs,fraw,f0=point('source',s);Rt,Rraw,R0=point('out',t)
            carrier=np.exp(1j*B*((s-s0)-(t-t0)))[:,None]
            check1=use(Rt,use(U,fs));check2=1j*carrier*use(Rraw,use(W,fraw))
            diff=max(norm(check1-check2,axis=1))/max(max(norm(check1,axis=1)),1.e-22)
            assert diff<1.e-6,(tag,j,core,diff)
            checks.append(diff)
            coeff=np.exp(1j*B*(q['path_mm'][j]*1000.+200.))
            nominal=q['path_mm'][j]
            path=nominal+((s-s0)-(t-t0))*.001
            variable=10**(-.005*path/20.)
            assert min(path)>=0.
            for kind,M in [('all',U),('family',U*mask),('odd',U*mask*np.array([0.,1.,1.])),('fund_input',U*np.array([1.,0.,0.]))]:
                for fixed,launch,readout in [('frozen',f0,R0),('source',fs,R0),('receiver',f0,Rt),('both',fs,Rt)]:
                    if kind!='all' and fixed in ('source','receiver'):continue
                    y=use(readout,use(M,launch))
                    ends=[180.]if(kind!='all'or fixed!='both')else[140.,180.,220.]
                    for end in ends:
                        width=T0[:,4]*gate(T0[:,5],end)
                        v=y*width[:,None];a=v.sum(axis=0)
                        term=v*coeff*variable[:,None];observed=term.sum(axis=0)
                        z=code(core,source,receiver)+'_'+kind+'_'+fixed+'_'+str(int(end))
                        waves[z]=observed
                        if end==180. and kind=='all'and fixed in ('both','frozen'):
                            traces[z+'_increments']=term
                            traces[z+'_s_um']=s;traces[z+'_t_um']=t
                        local=norm(term,axis=1)
                        rows.append(dict(**header,core=core,family=kind,evolution=fixed,end_um=end,quadrature_nodes=len(t),
                            post_pre_alpha_db=db(power(a)),post_fixed_path_db=db(power(a))-.005*nominal,
                            post_db=db(power(observed)),fund_db=db(abs(observed[0])**2),
                            peak_path_shift_um=max(abs(path-nominal))*1.e3,path_attenuation_shift_db=db(power(observed)/power(a))+.005*nominal,
                            cancellation_ratio=norm(observed)/sum(local),term_norm_sum_db=db(sum(local)**2),
                            direct_gauge_check=diff,key=z,absolute_valid=False))
        print(tag,mesh,level,int(source),int(receiver),int(time.perf_counter()-wall),'s',flush=True)
    cwrite('summary.csv',rows);cwrite('monitor.csv',watch);cwrite('operators.csv',e.log.values())
    cwrite('sources.csv',manifest(paths))
    np.savez_compressed('fields.npz',**waves)
    np.savez_compressed('trajectory.npz',**traces,beta=b,carrier=B)
    jwrite('checks.json',dict(board=tag,level=level,mesh=mesh,directed=nr,observations=len(rows),operators=len(e.log),
       anchors='replayed broad orientation stores'if anchor is not None else'independently evaluated at same geometric stations',
       max_anchor_error=max(x['center_error']for x in watch)if anchor is not None else None,
       maximum_demodulation_check=max(checks),seconds=time.perf_counter()-wall,
       scope='projected isolated source and receiver evolve separately on the full transverse reduced basis. In-core transfer restricted to three guided modes.',
       co_center='analytic sinc with modal factors at center on the exact straight only. Evolving profiles at each sampled node on remaining spans.',
       terms='complex contributions include carrier and 0.005 dB/mm material attenuation on the actual path through each station',
       omissions='incident and scattered radiation, polarization, depletion, unrecorded interactions and physical background',absolute_valid=False))
if __name__=='__main__':model(sys.argv[1],sys.argv[2],int(sys.argv[3]))
