"""Independent test of square cross-section orientation along a 3D curve.

The transported (Bishop) square is the nominal convention. An alternative
keeps its first transverse axis parallel to the board at every point.
A unitary rotation on the full *retained* Galerkin space connects midpoint
frames; no projection onto a guided subspace is used for propagation.
"""
from sem_forward import CONFIGS,Solver,rule
from common import *
from scipy.linalg import eigh,expm
from collections import Counter
import argparse,psutil
G=ROOT/'01_geometry_extraction'
OUT=ROOT/'12_robustness'/'roll'
WORK=S/'orientation'
Q=S/'queues'/'orientation'

def gen(sol):
    c=sol.c; n=len(sol.x)
    D=np.zeros((n+2,n+2))
    i=0
    for p in c.deg+c.deg[-2::-1]:
        _,w,M=rule(p)
        D[i:i+p+1,i:i+p+1]+=w[:,None]*M
        i+=p
    J=sol.weights
    D=D[1:-1,1:-1]/np.sqrt(J[:,None]*J[None,:])
    dtest=np.max(abs(D+D.T))
    assert dtest<1.e-10
    U=sol.U;D=U.T@D@U
    X=sol.clad[1]
    # x fast. Active pattern rotation by positive phi, f'(x)=f(R(-phi)x).
    A=np.kron(X,D)-np.kron(D,X)
    assert np.max(abs(A+A.T))<1.e-9
    e,V=eigh(1j*(A-A.T)/2)
    W=V.conj().T
    def rotate(u,dtheta):
        if abs(dtheta)<1.e-14:return u
        return V@(np.exp(-1j*e*dtheta)*(W@u))
    v=sol.modes[1];w=sol.modes[2]
    a=.012
    co=(w@rotate(v,a)).real
    back=np.linalg.norm(rotate(rotate(v,a),-a)-v)
    assert 0.9<co/a<1.1 and back<1.e-10,(co/a,back)
    return rotate,dict(skew_residual=dtest,oddX_to_Y_slope=co/a,inverse_error=back)
def orientation(r,offset):
    B=np.stack([r['frame_x'],r['frame_y'],r['t']],axis=1)
    k=r['kx_mm_inv'];l=r['ky_mm_inv']
    A=np.array([[0.,0.,k],[0.,0.,l],[-k,-l,0.]])
    U=B@expm(A*offset)
    # If transported x makes positive angle phi to the board horizontally
    # referenced normal pair, the point coordinates transform as R(+phi).
    return math.atan2(U[2,0],U[2,1])
def data(sol,rot,cur,ds):
    u=sol.apply(sol.c.lead,0.,0.,sol.start)[0]
    phi=0.;peak=0.;err=0.;n=0;worst=0.;total=0.
    for (L,k,l),r in zip(cur['sequence'],cur['analytic']):
        assert abs(phi-orientation(r,0))<1.e-9
        delta=orientation(r,L*.001)-phi
        count=max(1,math.ceil(L/ds)) if abs(delta)>1.e-10 else 1
        for j in range(count):
            q=orientation(r,(j+.5)*L*.001/count)
            ca,sa=math.cos(q),math.sin(q)
            previous=np.vdot(u,u).real
            u=rot(u,q-phi)
            worst=max(worst,abs(np.vdot(u,u).real-previous))
            u,e=sol.apply(L/count,ca*k-sa*l,sa*k+ca*l,u)
            peak=max(peak,np.vdot(u,u).real-previous)
            err+=e*L/count;n+=1;phi=q
        q=orientation(r,L*.001)
        u=rot(u,q-phi)
        phi=q
        total+=L
    u=sol.apply(sol.c.lead,0,0,u)[0]
    ref=sol.apply(2*sol.c.lead+total,0,0,sol.start)[0]
    p=abs(sol.modes@u)**2;r=abs(sol.modes@ref)**2
    assert peak<1.e-8 and worst<1.e-9 and abs(math.degrees(phi)-cur['stats']['twist_to_board_deg'])<1.e-7
    return dict(segments=n,rotation_power_error=worst,maximum_step_gain=peak,rounding_integral_rad=err,
          roll_deg=math.degrees(phi),fund_db=-10*math.log10(p[0]/r[0]),guided_db=-10*math.log10(p.sum()/r.sum()),
          window_db=-10*math.log10(np.vdot(u,u).real/np.vdot(ref,ref).real),end_x=p[1],end_y=p[2])
def plan():
    cases=jread(G/'centerlines.json')
    picks=cread(G/'occurrences.csv')
    a=next(r['id'] for r in picks if r['board']=='Z2177' and r['route_id']=='637' and r['kind']=='skew_turn')
    b=next(r['id'] for r in picks if r['board']=='Z1778' and r['route_id']=='741')
    c=next(r['id'] for r in picks if r['board']=='Z1778' and r['route_id']=='117')
    d=next(r['control_id'] for r in cread(G/'matched_endpoints.csv') if int(r['route_id'])==637)
    assert abs(cases[c]['stats']['twist_to_board_deg'])<1.e-8
    pri={r['id'] for r in picks if r['board'] in ('Z1778','Z2177') and cases[r['id']]['stats']['n_inclined_arcs']}
    group=list(dict.fromkeys([a,b,c,d]+sorted(pri)))
    assert len(pri)==22
    jobs=[('h24w',i,ds) for i in [a,b,c,d] for ds in ([500,250,125,62.5] if i in (a,b) else [250])]
    jobs+=[('h24w',i,ds) for i in group[4:] for ds in [250,125]]
    jobs+=[('h28w',i,ds) for i in [a,b] for ds in [250,125,62.5]]
    return cases,jobs

def main(args):
    cases,jobs=plan()
    identity=uid({i:sha(Path(__file__).parent/(i+'.py')) for i in ['sem','sem_forward','roll_transport']})
    rows=[];level=None;sol=None
    Q.mkdir(parents=True,exist_ok=True);jwrite(Q/'plan.json',jobs)
    for idx,(key,h,ds) in enumerate(jobs):
        record=dict(id=h,step_um=ds,level=key,geometry=uid(cases[h]),implementation=identity)
        f=WORK/(uid(record)+'.json')
        if f.exists():row=jread(f)
        elif args.run:
            while True:
                mem=psutil.virtual_memory().available/2**30;cpu=psutil.cpu_percent(interval=.45)
                with (Q/'resource.csv').open('a',newline='') as g:csv.writer(g).writerow([utc(),cpu,mem,idx,key,h,ds])
                if (Q/'stop').exists():return
                if cpu<88 and mem>(1.59 if key==level else 1.86) and not (Q/'pause').exists():break
                time.sleep(16)
            t=time.monotonic()
            if key!=level:
                if level is not None:del sol,rot
                sol=Solver(CONFIGS[key],cache=False)
                rot,info=gen(sol);level=key
            ref=sol.run(cases[h]['sequence'])
            w=data(sol,rot,cases[h],ds)
            row=dict(**record,**info,**w,**{'bishop_'+k:ref[k] for k in ['fund_db','guided_db','window_db','end_x','end_y']},
              **{'change_'+k:w[k]-ref[k] for k in ['fund_db','guided_db','window_db','end_x','end_y']},
              seconds=time.monotonic()-t)
            jwrite(f,row)
            print(utc(),idx+1,h,key,ds,round(row['seconds'],2),*[round(row['change_'+s+'_db'],9) for s in ['fund','guided']],flush=True)
        else:continue
        assert all(row[k]==v for k,v in record.items())
        rows.append(row)
        cwrite(OUT/'transport.csv',rows)
        jwrite(Q/'checkpoint.json',dict(utc=utc(),total=len(jobs),completed=len(rows),failed=[],active=[]))
        if args.pilot and idx==1:break
    if args.final:
        assert len(rows)==len(jobs)
        for r in rows:
            if abs(r['roll_deg'])<1.e-8:assert abs(r['change_fund_db'])<1.e-8
        for key in ['fund','guided']:
            x=max(rows,key=lambda r:abs(r['change_'+key+'_db']))
            print(key,x)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('run','pilot','final'):p.add_argument('--'+k,action='store_true')
    main(p.parse_args())

