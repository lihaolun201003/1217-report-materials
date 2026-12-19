"""Preserve every unweighted single-node complex 3 x 3 response in addition to the original panel integrals."""
from board_base import *
from trace_operator import get,panels,nodes,gate,mapping,CONFIG,WINDOW,reduce,T,dot
from trace_fields import CHOICES,MESH,single
from angular_basis import MODE,mesh
from history_xt import table
from numpy.linalg import norm
import numpy as np
import time
FIRST=('O2','Z1778','Z2177')
def job(tag,k,test=False):
    isdeep=tag in FIRST
    deps=['board_signed_gauge','board_angular_basis','board_traj_geom_'+tag]
    if tag in CHOICES:deps+=['board_curve_'+tag+'_'+k]
    if not test:deps+=['board_crosspilot_O2_C']
    assert not test
    name='crossreplay_'+tag+'_'+k
    deps+=['board_crossfull_'+tag+'_'+k]
    return (name,'crossfull_archive.py',[tag,k,'0'],
      ['checks.json','controls.csv','operators.npz','panels.npz','channels.csv','sources.csv','stats.csv','nodes.npy'],
      dict(lane='num',group='board_true_core',ram=756,limit=3,priority=(12.088 if isdeep else 19.15)+.024*list(CONFIG).index(k),
           timeout=28800,deps=deps))
def apply(M,v):return np.einsum('kij,kj->ki',M,v)
def power(x):return np.sum(abs(x)**2,axis=-1)
def resample(q,C,k,test,tag,old):
    n=CONFIG[k][0]
    select=np.zeros(len(q['source']),bool)
    if test:select[old['trace_row0']]=True
    else:select[:]=True
    active=np.flatnonzero(select);local=np.full(len(select),-1,dtype=int);local[active]=np.arange(len(active))
    idx,lo,hi,co=panels(q,C,k,select)
    assert min(np.diff(idx))>=0
    key,s,w,flat=nodes(idx,lo,hi,co,n)
    rep=np.repeat(np.arange(len(idx)),np.where(co,1,n))
    assert len(key)==len(rep)and np.array_equal(idx[rep],key)and min(s-lo[rep])>0.and min(hi[rep]-s)>0.
    u=.5*(lo+hi);t=np.empty_like(u);d=np.empty_like(u);c=np.empty_like(u)
    for m in range(0,len(u),16000):
        sl=slice(m,m+16000);t[sl],d[sl],c[sl],*_=mapping(C,q,idx[sl],u[sl])
    plan=dict(trace_row0=idx,local_row0=local[idx],source_um=u,receiver_um=t,panels_um=hi-lo,co_middle=co,
            gap_um=d,cos_angle=c,first_station0=np.r_[0,np.cumsum(np.where(co,1,n))][:-1])
    return active,local[key],s,w,flat,rep,plan
def verify_controls(tag,k,old,q,take,arrays):
    controls=[]
    if old is None:
        # Independent pulse sums are checked against the direct whole-tube integrals for every board.
        return [dict(board=tag,level=k,source=None,receiver=None,independent_selected=False,
                max_spectral_relative=None,max_absolute=None,reason='No extra archived selected-site run on this board. Direct and panel reductions checked internally.')]
    ix={int(v):j for j,v in enumerate(take)}
    for l,v in enumerate(old['trace_row0']):
        j=ix[int(v)]
        assert (q['source'][v],q['receiver'][v])==(old['source'][l],old['receiver'][l])
        keys=['operator_140','operator_180','operator_220','total_variation']
        d=[norm(arrays[k0][j]-old[k0][l],2)for k0 in keys]
        rel=[y/max(norm(old[k0][l],2),1.e-25)for y,k0 in zip(d,keys)]
        assert max(rel)<1.e-7 and max(d)<1.e-12,(tag,k,v,d,rel)
        controls.append(dict(board=tag,level=k,source=q['source'][v],receiver=q['receiver'][v],independent_selected=True,
            trace_row0=v,max_spectral_relative=max(rel),max_absolute=max(d),
            reason='Earlier direct Cartesian overlap, independently batched. Identical geometry, nodes, input modes and aperture.'))
    return controls
def run(tag,k,test):
    tic=time.perf_counter()
    p=JOB/f'traj_geom_{tag}';r=JOB/f'sresp_{tag}';direct=JOB/f'curve_{tag}_{k}'
    files=[Path(__file__),HERE/'board_base.py',HERE/'trace_geometry.py',HERE/'trace_operator.py',HERE/'trace_fields.py',HERE/'angular_basis.py',
       MODE,JOB/'angular_basis/task.json',p/'curve.npz',p/'task.json',p/'intervals.csv',JOB/'signed_gauge/overlap.csv',
       r/'powers.npz',r/'task.json']
    old=None
    if tag in CHOICES:
        old=table(direct/'observables.npz');files.extend([direct/'observables.npz',direct/'task.json',direct/'selected.csv'])
    q,C=get(tag);D=table(MODE);g,order=MESH[k];core=mesh(D,g)
    take,key,s,w,straight,rep,plan=resample(q,C,k,test,tag,old)
    files.append(HERE/'crossfull_production.py')
    count=len(take);m=len(plan['trace_row0'])
    transforms={name:np.zeros((count,3,3),complex)for name in ('operator_140','operator_180','operator_220','no_longitudinal','exact_center')}
    total=np.zeros((count,3,3));bands=np.zeros((m,3,3),complex);error=0.;checked=0;crossed=0;min_sep=np.full(count,1.e9)
    panel_n=np.bincount(plan['local_row0'],minlength=count);sample_n=np.bincount(key,minlength=count)
    print(tag,k,'rows',count,'panels',m,'nodes',len(key),'core points',len(key)*g*g,flush=True)
    dtype=np.dtype([('local_row0','<i4'),('s_um','<f8'),('t_um','<f8'),('gap_um','<f8'),
                    ('weight_um','<f8'),('co_middle','?'),('response_per_um','<c16',(3,3))],align=True)
    cache=np.lib.format.open_memmap('nodes.npy',mode='w+',dtype=dtype,shape=(len(key),))
    batch=max(1,38000//(g*g));last=time.perf_counter()
    for a in range(0,len(key),batch):
        sl=slice(a,a+batch);z=key[sl];h=w[sl];mark=straight[sl]
        t,d,c,speed,H,U,err,check,x=single(C,q,D,core,take[z],s[sl],h,mark,order)
        batch0=cache[sl]
        batch0['local_row0']=z;batch0['s_um']=s[sl];batch0['t_um']=t
        batch0['gap_um']=d;batch0['weight_um']=h;batch0['co_middle']=mark;batch0['response_per_um']=U
        error=max(error,err);checked+=check;crossed+=x
        np.minimum.at(min_sep,z,d)
        weight=h*gate(d,180.)
        for limit in WINDOW:
            scale=(h*gate(d,limit))[:,None,None]
            reduce(z,U*scale,transforms['operator_'+str(int(limit))])
        scale=weight[:,None,None]
        reduce(z,1j*H*scale,transforms['no_longitudinal'])
        reduce(z,U*(weight*mark)[:,None,None],transforms['exact_center'])
        reduce(z,abs(U)*scale,total);reduce(rep[sl],U*scale,bands)
        if time.perf_counter()-last>45.:
            elapsed=time.perf_counter()-tic
            print(tag,k,a,'of',len(key),'pct',round(100.*a/len(key),2),'elapsed',round(elapsed,2),'s',flush=True)
            last=time.perf_counter()
    cache.flush();del batch0,cache
    M=transforms['operator_180']
    replay_error=None
    original=JOB/f'crossfull_{tag}_{k}'
    if Path.cwd().name.startswith('crossreplay_'):
        saved=table(original/'operators.npz');files.extend([original/'operators.npz',original/'task.json'])
        replay_error=max(float(np.max(abs(A-saved[h])))for h,A in transforms.items())
        assert replay_error<1.e-14
    restore=np.zeros_like(M);reduce(plan['local_row0'],bands,restore)
    diff=norm(restore-M,2,axis=(1,2));delta=diff/np.maximum(norm(M,2,axis=(1,2)),1.e-24)
    assert max(diff)<1.e-12 and max(delta)<1.e-6
    transforms['total_variation']=total
    refs=verify_controls(tag,k,old,q,take,transforms)
    mapping0=np.full(len(q['source']),-1,dtype=int);mapping0[take]=np.arange(count)
    rev=mapping0[q['reverse_row0'][take]];assert min(rev)>=0 and np.array_equal(rev[rev],np.arange(count))
    sec0=q['broad_row0'][take]
    with np.load(r/'powers.npz',allow_pickle=False)as h:
        f=h['h28w_incident'][sec0];R=h['h28w_receiver_suffix'][sec0]
        assert np.array_equal(h['source'][sec0],q['source'][take])
    source=q['source'][take];dest=q['receiver'][take];s0=q['station_um'][take]
    length=(s0+C.L[dest]-s0[rev])*.001
    vals=[]
    for label,A in [('source',M),('receiver',-T(M[rev]).conj())]:
        v=apply(A,f);y=apply(R,v)
        same=A*np.array([[1.,0.,0.],[0.,1.,1.],[0.,1.,1.]])[None,...]
        same_port=apply(R,apply(same,f));only_F=apply(R,A[:,:,0]*f[:,:1]);only_XY=apply(R,apply(A[:,:,1:],f[:,1:]))
        assert max(norm(only_F+only_XY-y,axis=1))<1.e-12
        for b,v0 in enumerate(take):
            estimated=db(power(y[b]))
            dB_out=lambda value: db(value*10**(-.0005*length[b]))
            vals.append(dict(board=tag,source=source[b],receiver=dest[b],level=k,chart=label,trace_row0=v0,
              nearest_co=q['exact_co'][v0],angle_deg=q['angle_deg'][v0],gap_um=q['gap_um'][v0],path_mm=length[b],
              local_db=db(power(v[b])),post_pre_alpha_db=estimated,post_db=dB_out(power(y[b])),
              port0_db=dB_out(abs(y[b,0])**2),same_family_db=dB_out(power(same_port[b])),
              input_fund_db=dB_out(power(only_F[b])),input_odd_db=dB_out(power(only_XY[b])),
              cross_family_shift_db=db(power(y[b])/power(same_port[b])) if power(same_port[b])>0 else None,absolute_valid=False))
    stats=[]
    for b,v0 in enumerate(take):
        stats.append(dict(board=tag,level=k,trace_row0=v0,source=source[b],receiver=dest[b],panels=panel_n[b],stations=sample_n[b],
          nearest_um=q['gap_um'][v0],mesh_nearest_um=min_sep[b],panel_replay_error=diff[b],panel_replay_relative=delta[b],
          total_variation_norm=norm(total[b],2),operator_norm=norm(M[b],2),relative_transfer=norm(M[b],2)/max(norm(total[b],2),1.e-25),absolute_valid=False))
    transforms.update(source=source,receiver=dest,trace_row0=take,broad_row0=sec0,reverse_row0=rev,path_mm=length,nearest_um=q['gap_um'][take],
        station_um=s0,beta=D['beta'],exact_co=q['exact_co'][take],angle_deg=q['angle_deg'][take])
    np.savez_compressed('operators.npz',**transforms);np.savez_compressed('panels.npz',**plan,operator_180=bands)
    cwrite('channels.csv',vals);cwrite('stats.csv',stats);cwrite('controls.csv',refs)
    cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(board=tag,tier=k,selected_only=test,directed=count,panels=m,stations=len(key),samples_in_core=len(key)*g*g,
       order_transverse=g,order_exterior=order,order_long=CONFIG[k][0],max_projection_difference_um=error,n_independent_checks=checked,
       joints_corrected=crossed,peak_panel_replay_relative=max(delta),peak_panel_replay_absolute=max(diff),
       max_selected_replay=max((r['max_spectral_relative']for r in refs if r['independent_selected']),default=None),
       reference='Nearest qualifying connected interval only. Isolated modes and matched incoming and suffix projections at the reference station. Source and receiver volumes retained separately.',
       storage='Original panel integrals and all three tapers. nodes.npy stores the source chart including i and longitudinal phases, prior to weight and taper. Coextensive center includes the analytic sinc.',
       prior_replay_max_absolute=replay_error,
       exclusions='radiation, depletion, polarization, unselected or disjoint regions, measured background',elapsed_seconds=time.perf_counter()-tic,absolute_valid=False))
if __name__=='__main__':run(sys.argv[1],sys.argv[2],bool(int(sys.argv[3])))
