"""Conditional vector phase transport in an isolated straight guide.

Within each of two complete scalar parity families, align full-vector modes
by energy-flux normalization then polar orientation to fixed scalar launch
profiles. No assumption of single-polarization separability is made. The
full propagation matrix is kept, without loss extraction or bend dynamics.
"""
from prepare_migration import P,R,V,sha,queue
import sys
sys.dont_write_bytecode=True
sys.path.insert(0,str(R/'17_AUTOMATION'))
from record import table,read,load,save
import math
from pathlib import Path
import re,json
D=P/'polbeat_controls'
CONTROL=[('w35',.25,35,1),('w42',.25,42,1),('ref2',.35,21,2),('r35',.175,35,1),('u35',.125,35,1)]
def prepare():
    D.mkdir(parents=True,exist_ok=True)
    plan=load(P/'polbeat_v2/request.json')
    src=R/'04_INTERLAYER_COUPLING/fem/ref_7w'
    old=load(src/'task.json')
    assert old['state']=='COMPLETED' and sha(src/'design.ind')==old['inputs']['design.ind']
    def fixed(f,b):
        if f.exists():assert f.read_bytes()==b
        else:f.write_bytes(b)
    def frozen(f,p):fixed(f,(json.dumps(p,indent=2)+'\n').encode())
    cases=[]
    for i,(tag,h,p,o) in enumerate(CONTROL):
        f=D/tag;d=f/'fem';d.mkdir(parents=True,exist_ok=True)
        base=src if o==1 else R/'04_INTERLAYER_COUPLING/fem/ref'
        text=(base/'design.ind').read_text(encoding='ascii')
        if o==2:text=f'fem_order = {o}\n'+text
        else:
            for key,v in [('grid_size',h),('grid_size_y',h),('boundary_min',-p),('boundary_min_y',-p),('boundary_max',p),('boundary_max_y',p)]:
                text,n=re.subn(r'(?m)^'+key+r' = [-0-9.]+$',f'{key} = {float(v)}',text);assert n==1
        fixed(d/'design.ind',text.encode('ascii'))
        frozen(d/'meta.json',dict(h=h,pad=p,order=o,source_sha=sha(base/'design.ind'),design_sha=sha(d/'design.ind'),n=6,width=7))
        frozen(f/'request.json',dict(plan,profiles=[tag],design_sha=sha(d/'design.ind')))
        ram=math.ceil(130+(2*p/h)**2*.017*(5 if o==2 else 1))
        spec={k:old[k] for k in ('lane','cmd','profile','threads','group','limit','precision_requested','deps')}
        spec.update(id='wfem_phase_'+tag,timeout=12000,cwd=d.relative_to(R).as_posix(),priority=29.481+.001*i,ram=ram,
                  expects=['out.nef','log.txt']+[f'out_{s}.m{k:02d}' for s in ('ex','ey','hx','hy','sz') for k in range(6)])
        cases.append(spec)
        cases.append(dict(id='bfit_vector_'+tag,cmd=['python','-B','../../vector_beat_v3.py','run'],group='bfit',limit=1,
                   cwd=f.relative_to(R).as_posix(),expects=['transport.csv','projection.csv','fields.csv','transport.npz','provenance.json'],
                   deps=[spec['id']],lane='post',priority=17.19,ram=660,threads=1,timeout=900))
    queue(P/'69c_vector_beat.queue.jsonl',cases)
def run():
    sys.path.insert(0,str(V/'scripts'))
    import numpy as np
    from numpy.linalg import svd,norm,eigh
    from fem_power import fields,K
    from postbeam import BFILES,BASIS,read_field
    from scipy.interpolate import RegularGridInterpolator
    request=load(D/'request.json')
    assert abs(K-2*np.pi/request['wave_um'])<1.e-10
    def basis(E,H,x,y,ids,n):
        a=E.reshape(len(n),-1);b=H.reshape(len(n),-1)
        A=a@b.T;G=(A+A.T)/2
        g,W=eigh(G)
        # The two exactly degenerate fundamental fields returned by FemSIM
        # can be nonorthogonal. In this block G commutes with all phases
        # and can be whitened exactly. Retain the strict Gram check for
        # distinct eigenvalues and report raw/whitened comparisons.
        if np.ptp(n)==0.:assert g.min()>.1 and g.max()/g.min()<10
        else:assert abs(g-1).max()<.005
        T=(W*g**-.5)@W.T;IT=(W*g**.5)@W.T
        assert norm(T@G@T-np.eye(len(n)),2)<1.e-11
        assert norm((G*n)-(G*n[:,None]),2)<1.e-10
        targets=[]
        for i in ids:
            u,v,f,_=read_field(BASIS/BFILES[i])
            sign=np.sign(np.sum(f*[1.,u[None,:],v[:,None]][i]))
            w=RegularGridInterpolator((v,u),f*sign,fill_value=0.,bounds_error=False)((y[:,None],x[None,:])).ravel()
            targets.append(w/norm(w))
        J=np.kron(np.eye(2),np.stack(targets))
        raw=T@a
        U,s,Vt=svd((raw/norm(raw,axis=1)[:,None])@J.T,full_matrices=False)
        Q=U@Vt
        assert abs(s-1).max()<.05
        return dict(T=T,IT=IT,Q=Q,s=s,G=G,g=g,n=n)
    def transport(z,L,n0):
        Q=z['Q'];p=np.exp(1j*K*L*(z['n']-n0))
        H=Q.T@(p[:,None]*Q)
        Hraw=Q.T@z['IT']@(p[:,None]*(z['T']@Q))
        err=norm(H.conj().T@H-np.eye(len(Q)),2)
        assert err<1.e-10 and norm(H-H.T,2)<1.e-10
        assert norm(H-Hraw,2)<1.e-6
        return H,Hraw,err
    evidence={};rows=[];powers=[];diag=[];data={}
    for tag in request['profiles']:
        d=D/'fem';assert D.name==tag and sha(d/'design.ind')==request['design_sha']
        task=load(d/'task.json');assert task['state']=='COMPLETED'
        meta=load(d/'meta.json');log=(d/'log.txt').read_text()
        assert 'SimTool: FemSIM' in log and 'Version: 2026' in log
        edge=round(2*meta['pad']/meta['h'])
        assert f'NN={(edge+1)**2} NE={edge**2}' in log
        dim=int(re.search(r'Matrix Dimension N = (\d+)',log).group(1))
        assert abs(dim/edge**2-3*meta['order']**2)<.25
        measured={}
        for name in ['out.nef']+[f'out_{p}.m{i:02d}' for i in range(6) for p in ('ex','ey','hx','hy','sz')]:
            measured[name]=sha(d/name);assert measured[name]==task['outputs'][name]
        evidence[tag]=dict(task=d.relative_to(R).as_posix(),task_sha=sha(d/'task.json'),
               design=sha(d/'design.ind'),data_sha=measured)
        a=np.loadtxt(d/'out.nef')
        assert a.shape==(6,3) and np.max(abs(a[:,2]))<1.e-9 and a[-1,1]>1.5
        n=a[:,1];x,y,E,H,meta=fields(d,n,range(6))
        full=E.reshape(6,-1)@H.reshape(6,-1).T
        leakage=norm(((full+full.T)/2)[:2,2:],2)
        assert leakage<.005
        z0=basis(E[:2],H[:2],x,y,[0],n[:2])
        z1=basis(E[2:],H[2:],x,y,[1,2],n[2:])
        names=['Ex_oddX','Ex_oddY','Ey_oddX','Ey_oddY']
        for name,z,target,offset in [('fund',z0,['Ex','Ey'],0),('odd',z1,names,2)]:
            data.update({f'{tag}_{name}_{k}':v for k,v in z.items()})
            diag.append(dict(profile=tag,family=name,ngrid_x=len(x),ngrid_y=len(y),
                gram_defect=max(abs(z['g']-1)),gram_condition=max(z['g'])/min(z['g']),
                whitened_defect=norm(z['T']@z['G']@z['T']-np.eye(len(z['g'])),2),exact_degeneracy_in_file=np.ptp(z['n'])==0.,
                cross_family_gram_norm=leakage,orientation_singular_min=min(z['s']),
                orientation_singular_max=max(z['s']),neff_span=np.ptp(z['n']),**meta,task_sha=sha(d/'task.json')))
            for i,t in enumerate(target):
                for j,v in enumerate(z['n']):
                    powers.append(dict(profile=tag,family=name,axis=t,fem_index=j+offset,neff=v,
                        coefficient=z['Q'][j,i],fraction=z['Q'][j,i]**2))
        for rid,L in request['lengths_um'].items():
            base,base_raw,err0=transport(z0,L,n[:2].mean())
            M,Mraw,err=transport(z1,L,n[:2].mean())
            data.update({f'{tag}_{rid}_fund':base,f'{tag}_{rid}_odd':M})
            for i,t in enumerate(names):
                f=i//2;p=M[:,i];pp=abs(p)**2
                relative=p[i]*base[f,f].conjugate()
                relative_raw=Mraw[i,i]*base_raw[f,f].conjugate()
                phase=np.angle(relative,deg=True)
                delta=K*L*.5e-9
                bound=sum(math.degrees(math.asin(delta/v)) for v in (abs(p[i]),abs(base[f,f]))) if min(abs(p[i]),abs(base[f,f]))>delta else None
                converted=sum(pp[j] for j in range(4) if j//2!=f)
                mixed=sum(pp[j] for j in range(4) if j%2!=i%2)
                rows.append(dict(profile=tag,source_rid=rid,axis=t,L_um=L,
                   retained_fraction=pp[i],power_to_other_polarization=converted,power_to_other_spatial_axis=mixed,
                   power_to_same_axis_other_polarization=pp[i^2],power_to_other_axis_same_polarization=pp[i^1],
                   power_to_other_axis_and_polarization=pp[i^3],fund_retained_fraction=abs(base[f,f])**2,
                   relative_phase_deg=phase,relative_phase_raw_minus_unitary_deg=np.angle(relative_raw*relative.conjugate(),deg=True),
                   rounded_neff_phase_allowance_deg=bound,rounded_neff_retention_allowance=min(1.,2*delta+delta**2),
                   raw_minus_unitary_norm=max(norm(M-Mraw,2),norm(base-base_raw,2)),closure_error=max(err,err0),
                   neff_sha=measured['out.nef'],source_task=task['id'],scope='isolated straight, six guided modes, fixed axes only'))
    table(D/'fields.csv',diag);table(D/'projection.csv',powers);table(D/'transport.csv',rows)
    np.savez_compressed(D/'transport.npz',**data)
    save(D/'provenance.json',dict(inputs=evidence,basis={str(BASIS/k):sha(BASIS/k) for k in BFILES},
        source=sha(Path(__file__)),model=sha(D/'request.json'),decoder={k:sha(V/'scripts'/k) for k in ['fem_power.py','postbeam.py']},
        table_sha=sha(D/'transport.csv'),matrix_sha=sha(D/'transport.npz')))
if __name__=='__main__':
    from pathlib import Path
    if sys.argv[1:]==['run']:
        assert Path.cwd().parent==D
        D=Path.cwd();run()
    elif sys.argv[1:]==['queue']:prepare()
    else:raise SystemExit('queue|run')
