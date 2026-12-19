"""Antiparallel contacts. A forward local branch is collected at the other INPUT."""
from arc_pair import (BASIS,BFILES,HERE,JOB,SCRIPTS,MODE,SEM,Engine,Full,lru_cache,make,exact_source,
                      norm,np,propagate,source_axis,serialize,readset,bounds,envelope,block,write_once,table)
from board_base import *
from local_axes import axis,frame,solve,Curve,dot
import re
AX=JOB/'local_axes'
GE=JOB/'terminal_geometry'
SITES={637:('Z2177',452,160.),396:('Z1778',393,3400.)}
LEVELS={637:{'C':(.35,.5,28.,4.,2),'M':(.25,.5,28.,4.,2),'W':(.25,.5,36.,4.,2),'F':(.25,.25,28.,2.,2),
    'U':(.2,.25,28.,2.,2),'P':(.25,.5,28.,4.,0),'J':(.25,.25,28.,2.,4)},
    396:{'C':(.35,1.,28.,12.5,0),'M':(.25,1.,28.,12.5,0),'W':(.25,1.,36.,12.5,0),
    'F':(.25,.5,28.,6.25,0),'U':(.2,.5,28.,6.25,0),'P':(.25,1.,28.,12.5,2)}}
FLIP=np.diag([-1.,1.,-1.])
def ident(src,tier,stage):return f'terminal{src}_{tier}_{stage}'
def folder(src,tier,stage):return JOB/ident(src,tier,stage)
def record(src):return jread(GE/f'pair{src}.json')
def unit(a):return a/norm(a)
def mode(rec,z):
    """Sample exact intersections. Columns of U,V give source and oriented receiver local bases in the computational plane."""
    A=Curve(rec['a'],[rec['i']]);B=Curve(rec['b'],[rec['j']]);s0,t0=rec['s0_um'],rec['t0_um']
    if rec['source']==396:
        s=s0+z
        a=A.at(s);H=frame(a);t=t0-z
        for _ in range(8):
            b=B.at(t)
            nt=dot(a[3],b[3]);dist=dot(b[0]-a[0],a[3]);assert max(nt)<-.999
            if max(abs(dist))<1.e-8:break
            t-=dist/nt
        assert max(abs(dist))<1.e-6
        P=np.zeros((len(s),2));Q=np.column_stack([dot(b[0]-a[0],a[k])for k in (1,2)])
        U=np.repeat(np.eye(3)[None,:,:],len(s),axis=0);V=H.transpose(0,2,1)@frame(b)@FLIP
        assert max(abs(V[:,0,1]))<1.e-8
        assert max(abs(a[4]-rec['sequence'][0][1]))<1.e-12
        tau=1.-a[4]*Q[:,0]-a[5]*Q[:,1]
    else:
        H=np.asarray(rec['H']);p0=np.array(rec['P'])
        s,p,U,k=solve(A,s0,p0,H,z)
        t,q,W,j=solve(B,t0,p0,H,z)
        P=p[:,:2];Q=q[:,:2];V=W@FLIP;tau=np.ones(len(z))
    assert np.all(np.diff(s)>0.)and np.all(np.diff(t)<0.)
    assert min(U[:,2,2])>.9 and min(V[:,2,2])>.9
    assert max(abs(np.linalg.det(U)-1.))<1.e-8 and max(abs(np.linalg.det(V)-1.))<1.e-8
    return dict(z=z+rec['half_um'],s=s,t=t,P=P,Q=Q,U=U,V=V,tau=tau)
def plane(M):
    r=M[:,:2,:2]-M[:,:2,2,None]*M[:,None,2,:2]/M[:,2,2,None,None]
    area=np.linalg.det(r);assert max(abs(area*M[:,2,2]-1.))<1.e-7
    a=np.diagonal(r,axis1=1,axis2=2)
    a=a*np.sqrt(area/np.prod(a,axis=1))[:,None]
    corners=np.array([[3.5,3.5],[-3.5,3.5],[3.5,-3.5],[-3.5,-3.5]])
    exact=corners@r.transpose(0,2,1);err=norm(exact-corners*a[:,None,:],axis=2).max(axis=1)
    return a*7.,err,exact
def sample(rec,step):
    half=rec['half_um'];m=math.ceil(2.*half/step-1.e-10)
    z=np.linspace(-half,half,m+1)
    a=mode(rec,z);b=mode(rec,.5*(z[1:]+z[:-1]))
    for q,v in (('P','U'),('Q','V')):
        a[q+'_error']=norm((a[q][1:]+a[q][:-1])*.5-b[q],axis=1)
        width,err,corners=plane(b[v])
        a[q+'_width']=width;a[q+'_shear']=err
    return a
def rowfmt(d):
    rows=[]
    for k,z in enumerate(d['z']):
        v=dict(z_um=z,source_um=d['s'][k],receiver_um=d['t'][k],X_source_um=d['P'][k,0],Y_source_um=d['P'][k,1],
             X_receiver_um=d['Q'][k,0],Y_receiver_um=d['Q'][k,1],gap_um=norm(d['Q'][k]-d['P'][k]),
             measure_receiver=d['tau'][k])
        for h in ('U','V'):
            for i in range(3):
                for j in range(3):v[h+str(i)+str(j)]=d[h][k,i,j]
        rows.append(v)
    return rows
def geometry():
    sites=jread(AX/'cases.json');routes=jread(JOB/'targets/routes_analytic.json')
    files=[Path(__file__),HERE/'local_axes.py',HERE/'angular_geometry.py',HERE/'board_base.py',AX/'cases.json',AX/'axes.csv',AX/'task.json',
          JOB/'targets/routes_analytic.json',JOB/'targets/task.json']
    rows=[]
    for src,(tag,rx,half)in SITES.items():
        case=sites[f'{tag}_{src}_{rx}'];a=routes[tag][str(src)];b=routes[tag][str(rx)]
        assert case['nominal_direction']==-1 and case['forward_branch_reaches']=='IN'
        assert a['route_sha256']==case['source_hash']and b['route_sha256']==case['receiver_hash']
        U=np.array(case['source_axes_columns_world']);V=np.array(case['receiver_axes_columns_world'])@FLIP
        Z=unit(U[:,2]+V[:,2]);X=unit(U[:,0]+V[:,0]);X=unit(X-Z*(X@Z));Y=unit(np.cross(Z,X));H=np.stack([X,Y,Z],axis=1)
        assert norm(H.T@H-np.eye(3))<1.e-9
        rec=dict(board=tag,source=src,receiver=rx,a=a,b=b,i=case['source_primitive']['i'],j=case['receiver_primitive']['i'],
            s0_um=case['source_s_um'],t0_um=case['receiver_s_um'],P=case['world_origin_um'],H=(H if src==637 else U).tolist(),
            half_um=half,sequence=[[2.*half,*([0.,0.]if src==637 else case['source_curvature_per_um'])]],
            nominal_angle=case['nominal_heading_deg'],common_angle=case['smaller_heading_deg'],
            input_sha=a['route_sha256'],passive_sha=b['route_sha256'],terminal='IN',
            chart='fixed tangent bisector'if src==637 else'curved source following, first order metric')
        p=sample(rec,1.);g=norm(p['P']-p['Q'],axis=1)
        assert min(g[0],g[-1])>100.
        assert abs(g[round(half)]-norm(case['receiver_anchor_in_source_um']))<.001
        assert max(abs(p['s'][round(half)]-rec['s0_um']),abs(p['t'][round(half)]-rec['t0_um']))<.002
        rec.update(source_start_um=p['s'][0],source_end_um=p['s'][-1],receiver_start_um=p['t'][0],receiver_end_um=p['t'][-1])
        jwrite(f'pair{src}.json',rec)
        np.savez_compressed(f'profile{src}.npz',**p)
        cwrite(f'profile{src}.csv',rowfmt(p))
        rows.append(dict(board=tag,source=src,receiver=rx,terminal='IN',chart=rec['chart'],nominal_angle_deg=rec['nominal_angle'],
           acute_angle_deg=rec['common_angle'],min_center_gap_um=min(g),first_gap_um=g[0],last_gap_um=g[-1],length_um=2.*half,
           prefix_um=p['s'][0],tail_to_input_um=p['t'][-1],source_start_um=p['s'][0],source_end_um=p['s'][-1],
           receiver_start_um=p['t'][0],receiver_end_um=p['t'][-1],source_peak_rectangle_error_um=max(p['P_shear']),
           receiver_peak_rectangle_error_um=max(p['Q_shear']),max_metric_bias=max(abs(p['tau']-1.)),absolute_valid=False))
        print(rows[-1],flush=True)
    cwrite('geometry.csv',rows);cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(coordinates='World layout transformed to the stations and U,V columns saved for each slab. P and Q are centers in that plane.',
        phase='V retains positive Y and reverses X,T on the passive guide. It advances toward the other input.',
        representation='Equal-area axis aligned section. Reported corner error compares the full projected parallelogram and its rectangle. Signed conformal profile is additional on the long 396 arc.',
        cases=len(rows),terminal='IN',valid_at_nominal_output=False,absolute_valid=False))
def histories(n):
    files=[Path(__file__),HERE/'local_axes.py',HERE/'angular_geometry.py',HERE/'board_base.py',HERE/'angle_history.py',HERE/'states.py',
        SCRIPTS/'sem_forward.py',SCRIPTS/'sem.py',MODE,GE/'geometry.csv',GE/'task.json',JOB/'signed_gauge/overlap.csv']
    e=Engine(n);e.z.get=lru_cache(maxsize=4)(e.z.get);B=e.z.B
    arrays={};rows=[]
    for src,(tag,rx,half)in SITES.items():
        rec=record(src);files.extend([GE/f'pair{src}.json',GE/f'profile{src}.npz'])
        d=table(GE/f'profile{src}.npz');s=d['s'];t=d['t']
        f=propagate(e,rec['a'],s,'source');R=propagate(e,rec['b'],t,'back')
        code=f's{src}_'
        arrays.update({code+'s_um':s,code+'t_um':t,code+'incident':f,code+'to_other_input':R,
           code+'carrier_in':np.exp(1j*B*(s+100.)),code+'carrier_out':np.exp(1j*B*(t+100.))})
        for i in (0,round(half),-1):
            rows.append(dict(board=tag,source=src,receiver=rx,terminal='IN',level=n,z_um=d['z'][i],s_um=s[i],t_um=t[i],
              guided_power=norm(f[i])**2,odd_fraction=norm(f[i,1:])**2/norm(f[i])**2,X_relative_deg=np.angle(f[i,1]*f[i,0].conj(),deg=True),
              Y_relative_deg=np.angle(f[i,2]*f[i,0].conj(),deg=True),to_input_operator_norm=norm(R[i],2),absolute_valid=False))
        print(n,rows[-1],flush=True)
    np.savez_compressed('states.npz',carrier=B,**arrays)
    cwrite('checkpoints.csv',rows);cwrite('operators.csv',e.log.values());cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(tier=n,terminal='IN',phase='Local F,+X,+Y modes with common propagation removed. Passive X and T are reversed relative to the nominal receiver. The terminal lead is 100 um.',
        semantics='f at every station from isolated input. R from each matching receive station to the passive guide input. Power reference is the original launch before the prefix.',absolute_valid=False))
def initial():
    jobs=[('terminal_geometry','terminal_pair.py',['geometry'],['geometry.csv','checks.json','sources.csv','profile396.npz','profile396.csv',
        'profile637.npz','profile637.csv','pair396.json','pair637.json'],dict(lane='post',ram=380,priority=8.5,deps=['board_local_axes']))]
    for j,n in enumerate([28,24,32]):
        jobs.append((f'terminal_history_{n}','terminal_pair.py',['history',str(n)],['states.npz','checkpoints.csv','operators.csv','sources.csv','checks.json'],
           dict(lane='num',ram=740 if n<32 else 984,priority=11.972+.002*j,group='board_true_core',limit=3,
               deps=['board_terminal_geometry','board_signed_gauge'])))
    return feed('terminal_pairs_intro',jobs)
if __name__=='__main__':
    if sys.argv[1]=='geometry':geometry()
    if sys.argv[1]=='history':histories(int(sys.argv[2]))
