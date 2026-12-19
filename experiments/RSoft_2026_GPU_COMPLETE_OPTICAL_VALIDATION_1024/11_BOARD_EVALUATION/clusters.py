"""Multi-guide local coupled-mode operators on exact simultaneous parallel intervals."""
from board_base import *
from history_xt import table,mag
from angular_basis import SEM
from sections import clip
from states import Engine
from spatial import derive
from coupler import mixer
import time
from collections import defaultdict
from functools import lru_cache
from itertools import combinations
import numpy as np
from scipy.linalg import expm
def vec(a):return np.asarray(a,dtype=float)
def cluster_inputs():
    paths=[HERE/'board_base.py',HERE/'clusters.py',HERE/'sections.py',HERE/'states.py',SCRIPTS/'spatial.py']
    rows=[];profiles={};groups=defaultdict(list)
    for tag in BOARDS:
        file=JOB/f'class_{tag}/parallel_clusters.csv'
        paths.extend([file,BOARDS[tag]])
        routes=load(tag);paths.append(JOB/f'geo_{tag}/parallel.csv')
        ref={}
        for k,r in enumerate(cread(file)):
            i=int(r['guide']);s0=float(r['start_mm']);s1=float(r['stop_mm']);L=s1-s0
            if i not in ref:ref[i]=derive(routes[i-1]['parts'])
            route=ref[i]
            p=[v for v in route['analytic'] if v['s0_mm']-1.e-8<=s0 and s1<=v['s1_mm']+1.e-8]
            assert len(p)==1 and p[0]['kind']=='line3' and abs(p[0]['t'][2])<1.e-9
            axis=np.cross([0,0,1.],p[0]['t']);axis/=np.linalg.norm(axis)
            assert np.linalg.norm(axis-vec(p[0]['frame_x']))<1.e-7
            lead=[[100.,0.,0.]]+clip(route,0.,s0);ident=uid(lead)
            profiles[ident]=lead
            members=json.loads(r['receiver_ids']);position=json.loads(r['sense_dx_dy_um'])
            assert len(set(members))==len(position)>=2
            members,position=zip(*sorted(zip(members,position)))
            entry=dict(board=tag,cluster_index=k,guide=i,start_mm=s0,length_um=L*1e3,
                centre_route_sha=uid(routes[i-1]),prefix=ident,
                neighbours=members,relative_sign_dx_dy_um=position)
            rows.append(entry);groups[tag,i,round(s0,7)].append(entry)
    return rows,groups,profiles,paths
def launch():
    rows,groups,prof,files=cluster_inputs()
    e=Engine(28)
    vectors,nodes=e.execute(prof,{('P',k) for k in prof})
    heads=sorted(prof);index={k:i for i,k in enumerate(heads)}
    coeff=np.stack([vectors['P',k]@e.z.modes.T for k in heads])
    assert np.max(np.sum(abs(coeff)**2,axis=-1))<1.000001
    source=JOB/'states28';files.extend([source/'incident.csv',source/'states.npz'])
    checks=[];stored=table(source/'states.npz')
    for x in cread(source/'incident.csv'):
        if x['level']!='h28w' or x['compatible']!='True':continue
        match=groups[x['board'],int(x['source']),round(float(x['source_entry_mm']),7)]
        for r in match:
            f=coeff[index[r['prefix']],1]
            g=stored['incident'][int(x['input_index']),1]
            residual=np.linalg.norm(f-g)
            checks.append(dict(board=r['board'],cluster_index=r['cluster_index'],guide=r['guide'],event=x['event'],error=residual))
    assert checks and max(r['error'] for r in checks)<1.e-7
    cwrite('intervals.csv',rows);cwrite('crosscheck.csv',checks);cwrite('operators.csv',e.log.values());cwrite('sources.csv',manifest(files))
    np.savez_compressed('launch.npz',prefix_key=np.array(heads),coefficient=coeff,levels=np.array(['s28w','h28w']))
    jwrite('checks.json',dict(rows=len(rows),heads=len(heads),depth_nodes=nodes,reused_events=len(checks),max_error=max(v['error'] for v in checks)))
def stable_exponential(L):
    """Off-diagonal response from a converged Taylor series, checked against expm."""
    assert np.linalg.norm(L,2)<.5
    inc=1j*L
    step=inc.copy()
    for k in range(2,44):
        step=step@(1j*L)/k
        inc+=step
        if np.linalg.norm(step)<1.e-33:break
    assert k<43
    identity=np.eye(len(L))
    X=identity+inc
    resid=np.linalg.norm(X.conj().T@X-identity)
    sym=np.linalg.norm(X-X.T)
    direct=np.linalg.norm(X-expm(1j*L))
    assert max(resid,sym,direct)<1e-11
    return inc,resid,sym,direct
def project():
    sys.path.insert(0,str(SEM))
    from spectral import Core
    src=JOB/'cluster_launch';files=[Path(__file__),HERE/'coupler.py',HERE/'history_xt.py',SEM/'spectral.py',
           src/'intervals.csv',src/'launch.npz',SEM/'sem_board/local_coefficients.csv',SEM/'sem_board/meta.json']
    c=Core(16,96.,True)
    data=table(src/'launch.npz');idmap={v:i for i,v in enumerate(data['prefix_key'])}
    compare=defaultdict(list)
    for r in cread(SEM/'sem_board/local_coefficients.csv'):compare[round(float(r['dx_um']),8),round(float(r['dy_um']),8)].append(r)
    kernel={};tests=[]
    def coefficient(dx,dy):
        if abs(dx)<1.e-8:dx=0.
        if abs(dy)<1.e-8:dy=0.
        key=round(dx,8),round(dy,8)
        if key in kernel:return kernel[key]
        assert math.hypot(dx,dy)>=49.998,(dx,dy)
        a,b,d,g=c.evaluate(dx,dy,n=96)
        if dx==0. or dy==0.:d=0.
        M=np.array([[a,0.,0.],[0.,b,d],[0.,d,g]])
        r=compare.get(key,[])
        delta=None
        if r:
            ref=vec([float(r[0][k+'_um_inv']) for k in ('k0','kxx','kxy','kyy')])
            delta=np.linalg.norm(ref-[a,b,d,g])/np.linalg.norm(ref)
            assert delta<1.e-7
        tests.append(dict(dx_um=dx,dy_um=dy,gap_um=np.hypot(dx,dy),k0_um_inv=a,kxx_um_inv=b,kxy_um_inv=d,kyy_um_inv=g,
                    matching_directed_periods=len(r),relative_difference_to_sem_board=delta))
        kernel[key]=M
        return M
    rows=[];links=[];arrays={};count=0;minGap=1.e9
    for r in cread(src/'intervals.csv'):
        tag=r['board'];memb=json.loads(r['neighbours']);center=int(r['guide'])
        grid=vec([[1.,0.,0.]]+json.loads(r['relative_sign_dx_dy_um']))
        n=len(memb)+1;L=float(r['length_um'])
        H=np.zeros((3*n,3*n))
        for h,j in combinations(range(n),2):
            dx,dy=grid[j,1:]-grid[h,1:]
            minGap=min(minGap,float(np.hypot(dx,dy)))
            K=coefficient(dx,dy)
            H[h*3:h*3+3,j*3:j*3+3]=K
            H[j*3:j*3+3,h*3:h*3+3]=K.T
        U,err,rec,diff=stable_exponential(H*L)
        Q=U[3:,:3]
        isolated=np.vstack([1j*mixer(H[j*3:j*3+3,:3],L)[1] for j in range(1,n)])
        rid=f'g{count:05d}';count+=1
        arrays[rid+'_K']=H;arrays[rid+'_transfer_no_identity']=U
        base=dict(board=tag,cluster_index=r['cluster_index'],guide=center,start_mm=r['start_mm'],length_um=L,
           n_neighbours=n-1,n_out=int((grid[1:,0]>0).sum()),n_back=int((grid[1:,0]<0).sum()),operator_key=rid,
           unitarity=err,symmetric_residual=rec,exponential_residual=diff)
        for level,index in [('s28w',0),('h28w',1)]:
            f=data['coefficient'][idmap[r['prefix']],index]
            out=Q@f;independent=isolated@f
            totals=[];compar=[];backward=[];nominal=[]
            for z,j in enumerate(memb):
                ss=slice(3*z,3*(z+1))
                a=Q[ss];b=isolated[ss];p=mag(out[ss]);p0=mag(independent[ss])
                pos=grid[z+1,0]>0
                totals.append(p);compar.append(p0)
                (nominal if pos else backward).append(p)
                links.append(dict(**base,level=level,neighbour=j,phase_matched_direction='toward_OUT' if pos else 'toward_IN',
                    dx_um=grid[z+1,1],dy_um=grid[z+1,2],mixed_power=p,mixed_db=db(p),independent_power=p0,
                    independent_db=db(p0),multi_minus_pair_db=db(p/p0) if p0>0 else None,
                    operator_relative_change=np.linalg.norm(a-b,2)/np.linalg.norm(b,2),
                    pure_0_db=db(abs(a[0,0])**2),strong_odd_db=db(np.linalg.norm(a[1:,1:],2)**2),
                    centre_launch_odd_fraction=mag(f[1:])/mag(f),nominal_full_receiver=False))
            assert abs(sum(totals)-mag(out))<1.e-20+1.e-10*mag(out)
            rows.append(dict(**base,level=level,central_guided=mag(f),central_odd_fraction=mag(f[1:])/mag(f),
               pure_fund_local_sum_db=db(mag(Q[:,0])),strong_odd_local_sum_db=db(np.linalg.norm(Q[:,1:],2)**2),
               mixed_local_sum_db=db(sum(totals)),mixed_nominal_direction_sum_db=db(sum(nominal)),
               mixed_reverse_direction_sum_db=db(sum(backward)),independent_local_sum_db=db(sum(compar)),
               all_multi_minus_pair_db=db(sum(totals)/sum(compar)),peak_neighbour=memb[int(np.argmax(totals))],
               mixed_max_local_db=db(max(totals)),nominal_full_receiver=False))
        if count%500==0:print('checked',count,'operators',len(kernel),'kernels',flush=True)
    assert minGap>=49.998
    cwrite('couplings.csv',tests);cwrite('cluster_summary.csv',rows);cwrite('per_neighbour.csv',links)
    cwrite('sources.csv',manifest(files));np.savez_compressed('operators.npz',**arrays)
    jwrite('checks.json',dict(unique_intervals=count,modes=3,central_launch_history=['s28w','h28w'],distinct_K=len(kernel),
       raw_links_per_level=len(links)//2,minimum_mutual_gap_um=minGap,largest_unitarity_error=max(r['unitarity'] for r in rows),
       worst_exponential_error=max(r['exponential_residual'] for r in rows),
       maximum_interval_sum_change_db=max(abs(r['all_multi_minus_pair_db']) for r in rows),
       interpretation='local phase-matched forward couplings, same families; opposite nominal orientations travel toward inputs',
       nonlinear=False,full_route_scattering=False,nominal_receiver_valid=False))
if __name__=='__main__':
    (launch if sys.argv[1]=='launch' else project)()
