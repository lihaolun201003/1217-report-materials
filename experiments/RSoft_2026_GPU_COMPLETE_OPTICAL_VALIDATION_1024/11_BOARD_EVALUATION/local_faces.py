"""Actual physical endpoint cuts for the 14 priority directions and two double-contact O2 diagnostics."""
from board_base import *
from local_axes import frame,curves,dot
from angle_history import Engine,propagate
from flux_fields import Full,MODE,SEM,table,norm,leggauss
from functools import lru_cache
import numpy as np,time
AX=JOB/'local_axes'
GE=JOB/'local_face_state'
ARC=JOB/'arc_geometry'
TERM=JOB/'terminal_geometry'
PRIOR=JOB/'targets'
RAW=NEW/'05_REAL_3D_PROXIMITY'
APP={'C':(6,5.7,44.,12),'M':(8,4.,54.,16),'F':(11,3.,68.,18),'U':(14,2.5,75.,18)}
LEVELS=(24,28,32)
def inputs(key,rec,targets,routes,files):
    tag=rec['board'];src=rec['source'];dst=rec['receiver']
    r=targets.get(key);s0=rec['source_s_um'];t0=rec['receiver_s_um']
    P=np.zeros((3,2));S=np.repeat(np.eye(3)[None,:,:],3,axis=0)
    flip=int(rec['nominal_direction'])
    if src in (169,124):
        f=ARC/f'pair{src}.json';files.append(f);q=jread(f);a=q['a'];b=q['b']
        z=np.array([0,3400,4500]);s=q['start_um']+z
        h=ARC/f'profile{src}.csv';files.append(h)
        m=cread(h);t=np.array([float(m[i]['receiver_um']) for i in z])
        desc='O2 two contacts, full 4.5 mm local native window'
    else:
        a=routes[tag][str(src)];b=routes[tag][str(dst)]
        if r['selection']=='longest_exact_parallel':
            s=np.linspace(s0,float(r['source_s1_mm'])*1000.,3);t=np.linspace(t0,float(r['receiver_s_at_source1_mm'])*1000.,3)
            desc='longest exact parallel segment'
        elif src==530:
            f=JOB/'mix530_C_join/meta.json';files.append(f);q=jread(f)['real_geometry']
            s=np.array([q['entry_mm']*1000.,s0,q['exit_mm']*1000.]);t=np.array([q['points'][0][3]*1000.,t0,q['points'][-1][3]*1000.])
            desc='6 mm native window. Its closest anchor is upstream of this window'
        elif src==741:
            f=RAW/f'arc741/{tag}_C_prefix/case.json';files.append(f);q=jread(f)
            assert q['route_sha256s']==[a['route_sha256'],b['route_sha256']]
            s=np.array([q['active_ends_mm']*1000.-q['L'],s0,q['active_ends_mm']*1000.]);t=np.array([q['points'][0][3],t0,q['points'][-1][3]])
            desc='160 um native projected crossing window'
        else:
            assert key in ('Z2177_637_452','Z1778_396_393')
            f=TERM/f'profile{src}.npz';files.append(f);q=table(f)
            j=[0,len(q['z'])//2,-1];s=q['s'][j];t=q['t'][j];P=q['P'][j];S=q['U'][j]
            desc='320 um native bisector window'if src==637 else '6.8 mm native conformal arc window'
    assert rec['source_hash']==a['route_sha256'] and rec['receiver_hash']==b['route_sha256']
    left=curves(a);right=curves(b);A=left.at(s);B=right.at(t)
    K=frame(A)@S.transpose(0,2,1)
    Z=(K.transpose(0,2,1)@(B[0]-A[0])[:,:,None])[:,:,0]
    assert max(abs(Z[:,2]))<.001,(key,Z)
    Q=Z[:,:2]+P;V=K.transpose(0,2,1)@frame(B)@np.diag([flip,1.,flip])
    if key in ('Z2177_637_452','Z1778_396_393'):
        assert max(abs(Q-q['Q'][j]).ravel())<.001 and max(abs(V-q['V'][j]).ravel())<1.e-7
    if src in (530,741):
        ref=np.array(q['points'])[[0,-1],:2]
        assert max(abs(ref-Q[[0,-1]]).ravel())<.002,(key,ref,Q)
    assert min(S[:,2,2])>.8 and min(V[:,2,2])>.8 and abs(norm(Z[1])-norm(rec['receiver_anchor_in_source_um']))<.001
    return a,b,dict(s=s,t=t,P=P,Q=Q,U=S,V=V),desc
def state():
    sites=jread(AX/'cases.json')
    targets={r['board']+'_'+r['source']+'_'+r['receiver']:r for r in cread(PRIOR/'directed_14.csv')}
    routes=jread(PRIOR/'routes_analytic.json')
    files=[Path(__file__),HERE/'local_axes.py',HERE/'angle_history.py',HERE/'states.py',HERE/'angular_geometry.py',HERE/'board_base.py',
        MODE,SCRIPTS/'sem_forward.py',SCRIPTS/'sem.py',AX/'cases.json',AX/'task.json',PRIOR/'directed_14.csv',PRIOR/'routes_analytic.json',
        ARC/'task.json',TERM/'task.json',JOB/'signed_gauge/overlap.csv']
    rows=[];W=[];ops={};quick=[];e=Engine(28);e.z.get=lru_cache(maxsize=6)(e.z.get)
    for k,r in sites.items():
        a,b,z,desc=inputs(k,r,targets,routes,files)
        sign=r['nominal_direction'];s=z['s'];t=z['t']
        f=propagate(e,a,s,'source');R=propagate(e,b,t,'out'if sign>0 else'back')
        L=sum(w[0]for w in b['sequence']);tail=L-t if sign>0 else t
        key=k+'_'
        ops.update({key+q:v for q,v in z.items()})
        ops.update({key+'incoming':f,key+'suffix':R,key+'input_phase':np.exp(1j*e.z.B*(s+100.)),key+'output_phase':np.exp(1j*e.z.B*(tail+100.))})
        for i,name in enumerate(('entry','probe','exit')):
            rows.append(dict(key=k,board=r['board'],source=r['source'],receiver=r['receiver'],priority=k in targets,plane=name,plane_row0=i,
              selection=desc,terminal=r['forward_branch_reaches'],source_um=s[i],receiver_um=t[i],remaining_um=tail[i],power_path_mm=.001*(s[i]+tail[i]),
              gap_on_cut_um=norm(z['P'][i]-z['Q'][i]),input_power=norm(f[i])**2,input_odd_fraction=norm(f[i,1:])**2/norm(f[i])**2,
              suffix_norm=norm(R[i],2),inside_native_segment=bool(s[0]-.001<=s[i]<=s[-1]+.001),absolute_valid=False))
        if k in ('Z2177_637_452','Z1778_396_393','O2_124_122','O2_169_365'):
            back=sign<0;ref=JOB/('terminal_history_28'if back else'arc_history_28');files.extend([ref/'task.json',ref/'states.npz'])
            p=table(ref/'states.npz');base='s'+str(r['source'])+'_'
            j=[np.argmin(abs(p[base+'s_um']-v))for v in s]
            delta=max(max(abs(p[base+'incident'][j]-f).ravel()),max(abs(p[base+('to_other_input' if back else 'receiver_suffix')][j]-R).ravel()))
            assert delta<1.e-7,(k,delta)
            quick.append(dict(key=k,maximum_field_replay=delta))
        print(k,desc,flush=True)
    assert len(rows)==48 and sum(r['priority']for r in rows)==42
    np.savez_compressed('fields.npz',carrier=e.z.B,**ops)
    cwrite('cuts.csv',rows);cwrite('checks.csv',quick);cwrite('operators.csv',e.log.values());cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(cuts=len(rows),priority=14,extra=2,terminal_input_cases=sum(r['terminal']=='IN'for r in rows)//3,
      phase='Ordered F,+X,+Y, projected h28w field and suffix with common phase stored separately. At opposite-direction contacts both passive X and T are reversed.',
      reference='Local native window endpoint or exact parallel segment. Probe is the exact pair anchor or the midpoint of an exact parallel run.',
      omissions='No radiation, scattering or polarization in the projected histories.',absolute_valid=False))
def quadrature(c,pad,step,n):
    p=np.r_[min(c)-pad,max(c)+pad]
    for a in c:p=np.r_[p,a+np.array([-18.,-10.,-6.5,-4.,-3.5,-3.,0.,3.,3.5,4.,6.5,10.,18.])]
    p=np.unique(np.round(p,9));u,w=leggauss(n)
    cuts=[p[0]]
    for x,y in zip(p,p[1:]):cuts.extend(np.linspace(x,y,1+math.ceil((y-x)/step))[1:])
    z=np.array(cuts);l=z[:-1];v=np.diff(z)*.5
    return (l[:,None]+v[:,None]*(1.+u)).ravel(),(v[:,None]*w).ravel()
def norminv(G):
    a,V=np.linalg.eigh(G);assert min(a)>.98 and max(a)<1.02,(a,G)
    return (V*a**-.5)@V.conj().T
def analyze(F,P,Q,U,V,cfg):
    n,step,pad,k=cfg
    omega=7.22*norm(U[:2,2]-V[:2,2])
    # Limit each cell's phase variation as well as its geometric span.
    step=min(step,1.2*n/max(.01,omega))
    x,dx=quadrature([P[0],Q[0]],pad,step,n);y,dy=quadrature([P[1],Q[1]],pad,step,n)
    G=np.zeros((6,6),complex)
    for begin in range(0,len(y),96):
        xx,yy=np.meshgrid(x,y[begin:begin+96]);xx=xx.ravel();yy=yy.ravel()
        weights=np.sqrt(np.outer(dy[begin:begin+96],dx).ravel())
        def collect(c,H):
            a,b,t=(np.column_stack((xx-c[0],yy-c[1],np.zeros_like(xx)))@H).T
            h=F(a,b,order=k)[0]*np.exp(1j*F.d['beta'][:,None]*t)
            return h*(np.sqrt(H[2,2])*weights)
        Y=np.vstack((collect(P,U),collect(Q,V)));G+=Y.conj()@Y.T
    a=G[:3,:3];b=G[3:,3:];C=G[3:,:3];Z=norminv(b)@C@norminv(a)
    return Z,C,G,len(x)*len(y),max(norm(a-np.eye(3),2),norm(b-np.eye(3),2))
def calculate(tier):
    F=Full(table(MODE));data=table(GE/'fields.npz');rows=[];ops={};pairs={};start=time.monotonic()
    files=[Path(__file__),HERE/'board_base.py',HERE/'flux_fields.py',HERE/'angular_basis.py',MODE,SEM/'spectral.py',GE/'fields.npz',GE/'cuts.csv',GE/'task.json']
    for r in cread(GE/'cuts.csv'):
        key=r['key']+'_';i=int(r['plane_row0'])
        P,Q,U,V,f,R=[data[key+x][i]for x in ('P','Q','U','V','incoming','suffix')]
        token=b''.join(np.round(z,11).tobytes()for z in (P,Q,U,V))
        if token not in pairs:pairs[token]=analyze(F,P,Q,U,V,APP[tier])
        A,C,G,n,defect=pairs[token];leak=A@f;scale=10**(-.00025*float(r['power_path_mm']));u=scale*R@leak
        name=key+r['plane']+'_'
        for k,w in [('overlap',A),('unnormalized',C),('gram',G),('local',leak),('readout',u)]:ops[name+k]=w
        rows.append(dict(**r,tier=tier,points=n,gram_deviation=defect,overlap_norm=norm(A,2),max_leak_db=db(norm(A,2)**2),
          fundamental_column_db=db(norm(A[:,0])**2),odd_columns_db=db(norm(A[:,1:],2)**2),guided_leak_db=db(norm(leak)**2),
          post_guided_leak_db=db(norm(u)**2),source_norm=norm(f),post_fundamental_db=db(abs(u[0])**2),
          Gram_correction=norm(A-C),orthogonalization_gain=1./np.sqrt(1.-norm(A,2)**2)))
        if i==2:print(tier,key,'seconds',round(time.monotonic()-start,1),'max',rows[-1]['max_leak_db'],'actual',rows[-1]['guided_leak_db'],flush=True)
    cwrite('faces.csv',rows);cwrite('sources.csv',manifest(files));np.savez_compressed('operators.npz',**ops)
    jwrite('checks.json',dict(rows=len(rows),unique_integrals=len(pairs),tier=tier,settings=APP[tier],
       maximum_gram_deviation=max(r['gram_deviation']for r in rows),largest_mixed_leak_db=max(r['guided_leak_db']for r in rows),
       interpretation='Projection of a source-only three-mode state onto the isolated receive aperture. No physical coupling or radiation is included.',absolute_valid=False))
def submit(name,levels,first=True):
    jobs=[]
    if first:
        jobs.append(('local_face_state','local_faces.py',['state'],['cuts.csv','checks.csv','operators.csv','fields.npz','sources.csv','checks.json'],
          dict(lane='num',group='board_true_core',limit=3,ram=811,priority=12.072,
             deps=['board_arc_history_28','board_terminal_history_28','board_local_axes','board_mix530_C_join','board_signed_gauge'])))
    for j,k in enumerate(levels):
        deps=['board_local_face_state']+([]if k=='C' else ['board_local_face_C'])
        jobs.append(('local_face_'+k,'local_faces.py',[k],['faces.csv','operators.npz','sources.csv','checks.json'],
          dict(lane='num',group='board_true_core',limit=3,ram=432,priority=12.081+.002*j,deps=deps,timeout=9000)))
    return feed(name,jobs)
if __name__=='__main__':
    if sys.argv[1]=='state':state()
    else:calculate(sys.argv[1])
