"""Conditional terminal transfer matrices for routes 118, 209, 421 and 610.

The full-field closure is checked against the previous independent SEM solution.
Separate, prospective predictions hold the measured native modal coefficients
fixed. No native terminal assay enters the estimator.
"""
from kbar_sem import *
from record import read
from datetime import datetime,timezone
from itertools import product
import sqlite3
A=B/'terminal_models'
LEVELS=('LL','HH','mean','root')
def wrap(x):return (float(x)+180)%360-180
def setup():
    from prepare_kbar import frozen
    from verify_migration import readmon
    import numpy as np
    if (A/'plan.json').exists():return load(A/'plan.json')
    A.mkdir(exist_ok=True)
    src=load(D/'24/input.json')['source'];assert len(src)==6
    labels=list(src)
    inputs={};ends={};assignments=[]
    for name,row in src.items():
        path=R/row['source'];a=load(path/'case.json')
        assert sha(path/'case.json')==row['case_hash']
        seq=row['sequence'];i=(len(seq)//2+1) if name in ['209','421'] else len(seq)-3
        assert seq[i-1][1:]==[0.,0.] and seq[i][1:]!=[0.,0.]
        edge=100.+sum(v[0] for v in seq[:i]);cut=math.floor(edge-100.)
        lead=edge-cut;assert 100<=lead<101
        prefix=[[100.,0.,0.],*seq[:i-1],[seq[i-1][0]-lead,0.,0.]]
        assert seq[i-1][0]>lead and abs(sum(z[0] for z in prefix)-cut)<1.e-8
        suffix=[[lead,0.,0.],*seq[i:],[100.,0.,0.]]
        ends[name]=dict(edge=edge,cut=cut,lead=lead,prefix=prefix,suffix=suffix,seq_sha=a['sequence_sha256'])
        assert abs(sum(z[0] for z in prefix+suffix)-a['settings']['length_um'])<1.e-8
        if name=='118':continue
        m=readmon(path/'out.mon')
        q=m[np.searchsorted(m[:,0],cut)];assert q[0]==cut
        assert sha(path/'out.mon')==load(path/'task.json')['outputs']['out.mon']
        p=q[1]+q[3]+q[4]
        values=dict(window=q[2],guided=p,fund=q[1],oddX=q[3],oddY=q[4],
                    relX=wrap(q[6]-q[5]),relY=wrap(q[7]-q[5]),z_cut=cut,lead=lead,
                    source_sha=sha(path/'out.mon'),source=(path/'out.mon').relative_to(R).as_posix())
        old=name in ('209','421')
        assert min(q[1:5])>=0 and abs(q[2]-p)<.001
        tag=name if old else name[:2]
        inputs[tag]=values
        if old:
            direct=dict(input=tag,target=name,length=m[-1,0]-cut,native=[a['id']],kind='retrospective',incident_sha=None)
            assignments.append(direct)
    a0={q['tier']:q for q in read(B/'phase118/historical_input_states.csv')}
    for f in read(B/'phase118/mixed_mode_fields.csv'):
        powers=a0[f['amplitude_source']];phase=a0[f['phase_source']];tag=f['id']
        assert float(powers['z_um'])==ends['118']['cut']
        assert sha(Path(powers['source'])/'out.mon')==powers['monitor_sha256']
        inputs[tag]=dict(window=float(powers['window']),guided=float(powers['guided']),fund=float(powers['fund']),
             oddX=float(powers['oddX']),oddY=float(powers['oddY']),
             relX=float(powers['relative_phase_x_deg']),relY=float(phase['relative_phase_y_deg']),
             z_cut=ends['118']['cut'],lead=ends['118']['lead'],source_sha=powers['monitor_sha256'],
             phase_source_sha=phase['monitor_sha256'],source=powers['source'],phase_source=phase['source'])
        events=[];lengths=set()
        for grid in 'MU':
            p=B/'jobs'/('tail_r118_'+tag+'_D_'+grid);a=load(p/'case.json');c=a['settings']
            assert f['incident_sha256']==sha(p/'incident.dat')
            assert abs(c['lead']-ends['118']['lead'])<1.e-8
            lengths.add(math.floor(c['length_um']/c['dz'])*c['dz']);events.append(a['id'])
        assert len(lengths)==1
        assignments.append(dict(input=tag,target='118',length=lengths.pop(),native=events,
                               kind='terminal',incident_sha=f['incident_sha256']))
    for h,t in product(('O0','O1','O2'),repeat=2):
        p=B/'jobs'/('transfer610_'+h+'_'+t+'_M');a=load(p/'case.json');c=a['settings']
        assert a['details']['incident_sha256']==sha(p/'incident.dat')
        assert abs(c['lead']-inputs[h]['lead'])<1.e-8 and a['details']['source_monitor']==inputs[h]['source_sha']
        assignments.append(dict(input=h,target=t+'_610',length=math.floor(c['length_um']/c['dz'])*c['dz'],
                       native=[a['id']],kind='terminal',incident_sha=sha(p/'incident.dat')))
    assert len(assignments)==15
    with sqlite3.connect((R/'17_AUTOMATION/jobs.sqlite').as_uri()+'?mode=ro',uri=True,timeout=10) as db:
        status={key:state for key,state in db.execute("SELECT id,state FROM jobs WHERE id GLOB 'bpm_*'")}
    for q in assignments:
        q['state_at_registration']={k:status[k] for k in q['native']}
    metadata=dict(orders=list(LEVELS),dimensions=[24,28,32],ends=ends,inputs=inputs,targets=assignments,
       preregistration_utc=datetime.now(timezone.utc).isoformat(),tolerance_db=.005,replay_limit_db=1.e-7,
       sem_sha=sha(V/'scripts/sem.py'),root_sha=sha(V/'scripts/sem_forward.py'),
       acceptance='Matched raw transfer dB. Require same cut and measured endpoint with tolerance .05 um. A blind comparison requires native start after the prediction file closes. No substitution.',
       basis_hashes=load(P/'jobs/device_128d3afc96369b0500a8_F/case.json')['basis_sha256'])
    frozen(A/'plan.json',metadata)
    return metadata

def prepare():
    from prepare_kbar import frozen
    spec=setup()
    jobs=[]
    for i,n in enumerate(spec['dimensions']):
        d=A/str(n);d.mkdir(exist_ok=True)
        b=D/str(n);info=load(b/'task.json')
        assert info['state']=='COMPLETED' and sha(b/'results.csv')==info['outputs']['results.csv']
        frozen(d/'input.json',dict(dim=n,plan=sha(A/'plan.json'),version=sha(Path(__file__)),
                    archive_input=sha(b/'input.json'),archive_results=sha(b/'results.csv')))
        jobs.append(dict(id='bfit_tail_sem_'+str(n),lane='num',cmd=['python','-B',
               '../../../06_SPATIAL_BEND_CONVERGENCE/suffix_sem.py','run'],
               group='tailsem',limit=1,priority=11.233+.001*i,threads=1,ram={24:400,28:580,32:850}[n],timeout=3600,
               cwd=d.relative_to(R).as_posix(),deps=[] if i==0 else ['bfit_tail_sem_24'],
               expects=['predictions.csv','modal_response.csv','closure.csv','overlaps.csv','diagnostics.json']))
    queue(B/'76_suffix_sem.queue.jsonl',jobs)

def run():
    d=Path.cwd();assert d.parent==A
    query=load(d/'input.json');n=query['dim'];b=D/str(n)
    assert query['plan']==sha(A/'plan.json') and query['version']==sha(Path(__file__))
    p=load(A/'plan.json')
    assert p['sem_sha']==sha(V/'scripts/sem.py') and p['root_sha']==sha(V/'scripts/sem_forward.py')
    assert query['archive_input']==sha(b/'input.json') and query['archive_results']==sha(b/'results.csv')
    old=load(b/'input.json');match=old['nref']['matched']
    compare={(r['name'],r['case']):r for r in read(b/'results.csv')}
    sys.path.insert(0,str(V/'scripts'))
    import sem
    sem.CACHE=d/'private_cache'
    from sem_check import CONFIGS
    from sem_forward import root
    from postbeam import read_field
    from scipy.interpolate import RegularGridInterpolator
    import numpy as np
    c=CONFIGS[f's{n}w']
    class Scale(sem.Solver):
        def __init__(self,factor):
            self.factor=factor
            super().__init__(c,cache=False)
        def hamiltonian(self,kx,ky,damp=True):
            H=super().hamiltonian(kx,ky,damp)
            return H if not damp or self.factor==1. else self.factor*H.real+1j*H.imag
    class Forward(sem.Solver):
        def get(self,k):
            w,X,Y=low.get(k)
            return root(w,low.B),X,Y
    low=Scale(1.)
    variants={'LL':low,'HH':Scale(c.no/old['nref']['high']),'mean':Scale(c.no/match),'root':Forward(c,cache=False)}
    basis=low.modes.T;coords=low.x
    assert all(not m.cache and m.work.is_relative_to(d) and np.max(abs(m.modes-low.modes))<1.e-9 for m in variants.values())
    overlap=[];yx=np.meshgrid(coords,coords);area=np.outer(low.weights,low.weights)
    for name,hashval in sorted(p['basis_hashes'].items()):
        src=P/'jobs/v_even'/name;assert sha(src)==hashval
        x,y,f,_=read_field(src)
        g=RegularGridInterpolator((y,x),f,bounds_error=False,fill_value=0)
        physical=g((yx[1],yx[0]))*np.sqrt(area);physical/=np.linalg.norm(physical)
        v=(low.U.T@physical@low.U).ravel()
        overlap.append(low.modes@v)
    overlap=np.stack(overlap,axis=1)
    table(d/'overlaps.csv',[dict(sem_mode=i,native_mode=j,real=float(z.real),imag=float(z.imag),
        absolute=float(abs(z)),phase_deg=float(np.angle(z,deg=True))) for (i,j),z in np.ndenumerate(overlap)])
    main=np.diag(overlap)
    assert min(abs(main))>.998 and np.max(abs(overlap-np.diag(main)))<.001,overlap
    gauge=main/abs(main)
    def propagate(engine,u,seq):
        v=u.copy()
        for L,kx,ky in seq:
            assert L>0
            if v.ndim==1:v=engine.apply(L,kx,ky,v)[0]
            else:
                k,(a,e)=engine.transform(kx,ky)
                w,X,Y=engine.get(k)
                v=(X@(np.exp(1j*L*w[:,None])*(Y@v[a,:])))[e,:]
        return v
    def db(p,q):return float(-10.*np.log10(p/q))
    def observed(u):
        v=basis.T@u
        return dict(fund=v[:1],guided=v,window=u)
    def terms(vector,labels):
        H=vector.conj().T@vector
        p=float(H.real.sum());pure=float(np.trace(H).real)
        v={f'p_{s}':float(H[i,i].real) for i,s in enumerate(labels)}
        v.update({f'cross_{labels[i]}_{labels[j]}':float(2*H[i,j].real) for i in range(len(labels)) for j in range(i+1,len(labels))})
        assert abs(sum(v.values())-p)<1.e-10 and abs(np.linalg.norm(vector.sum(axis=1))**2-p)<1.e-9
        odd=vector[:,1]+vector[:,2];even=vector.sum(axis=1)-odd
        avg=float(np.linalg.norm(odd)**2+np.linalg.norm(even)**2)
        h=2*np.vdot(even,odd)
        assert abs(avg+h.real-p)<1.e-10 and avg>abs(h)
        return dict(**v,out=p,out_diagonal=pure,interference_db=db(p,pure),
              odd_mean_power=avg,odd_cos=float(h.real),odd_sin=float(-h.imag),
              peak_to_trough_db=db(avg-abs(h),avg+abs(h)),
              minimum_loss_relative_db=db(avg+abs(h),p),maximum_loss_relative_db=db(avg-abs(h),p))
    predictions=[];closures=[];responses=[]
    for method,engine in variants.items():
        # Verify the physical cut, propagation and residual decomposition
        # against the uncut route; no orthogonal part is discarded here.
        for aim,target in p['ends'].items():
            u=propagate(engine,engine.start,target['prefix']);a=basis.T@u
            remainder=u-basis@a
            comp=np.column_stack([basis*a[None,:],remainder])
            assert np.linalg.norm(comp.sum(axis=1)-u)<1.e-11
            assert np.linalg.norm(basis.T@remainder)<1.e-9
            final=propagate(engine,comp,target['suffix'])
            q=compare[aim,method];assert q['seq_key']==target['seq_sha']
            for scope,grid in observed(final).items():
                data=terms(grid,['fund','X','Y','other'])
                archive=float(q[scope]);error=db(data['out'],archive)
                assert abs(error)<p['replay_limit_db'],(aim,method,scope,error)
                omitted=float(np.linalg.norm(remainder)**2)
                projected=float(np.linalg.norm(grid[:,:3].sum(axis=1))**2)
                closures.append(dict(target=aim,method=method,dim=n,scope=scope,z_cut=target['cut'],
                    omitted_input=omitted,net_input=float(np.linalg.norm(u)**2),archive_power=archive,
                    replay_error_db=error,three_mode_out=projected,drop_residual_change_db=db(projected,archive),**data))
        for task in p['targets']:
            name=task['input'];state=p['inputs'][name];aim=task['target'];end=p['ends'][aim]
            seq=[z[:] for z in end['suffix']];seq[0][0]=state['lead']
            delta=task['length']-sum(x[0] for x in seq)
            assert -1.1<delta<1.e-6,delta
            seq[-1][0]+=delta
            amp=np.sqrt(np.array([state[k] for k in ('fund','oddX','oddY')])/state['guided'])
            amp=amp*np.exp(1j*np.deg2rad([0.,state['relX'],state['relY']]))*gauge
            assert abs(np.linalg.norm(amp)-1)<1.e-10
            U=propagate(engine,basis.astype(np.complex128),seq)
            # The final 3x3 matrix in the external modal phase convention.
            transfer=(basis.T@U)*gauge[None,:]*gauge[:,None].conj()
            assert np.linalg.norm(transfer,2)<=1+1.e-7
            direct=propagate(engine,basis@amp,seq);error=float(np.linalg.norm(direct-U@amp))
            assert error<1.e-8
            info=dict(history=name,target=aim,method=method,dim=n,kind=task['kind'],cut_to_bend_um=state['lead'],
                     measured_length_um=task['length'],length_adjustment_um=delta,source_sha=state['source_sha'],
                     native_ids=','.join(task['native']),incident_sha=task['incident_sha'],superposition_error=error)
            for (i,j),value in np.ndenumerate(transfer):
                responses.append(dict(**info,output_mode=i,input_mode=j,real=float(value.real),
                   imag=float(value.imag),power=float(abs(value)**2)))
            for scope,field in observed(U).items():
                columns=field*amp[None,:]
                data=terms(columns,['fund','X','Y'])
                norm=float(abs(amp[0])**2) if scope=='fund' else 1.
                assert data['out']<=1+1.e-7
                predictions.append(dict(**info,scope=scope,input=norm,raw_transfer_db=db(data['out'],norm),
                     diagonal_transfer_db=db(data['out_diagonal'],norm),pure_fund_transfer_db=db(data['p_fund'],float(abs(amp[0])**2)),
                     common_odd_dephased_db=db(data['odd_mean_power'],norm),**data))
        print(n,method,len(closures),len(predictions),flush=True)
    table(d/'predictions.csv',predictions);table(d/'modal_response.csv',responses);table(d/'closure.csv',closures)
    save(d/'diagnostics.json',dict(finished=datetime.now(timezone.utc).isoformat(),plan=query['plan'],
          code=query['version'],minimum_overlap=float(min(abs(main))),max_off_diagonal=float(np.max(abs(overlap-np.diag(main)))),
          predictions=len(predictions),responses=len(responses),closure_cases=len(closures),
          closure_db=max(abs(q['replay_error_db']) for q in closures),linearity=max(q['superposition_error'] for q in predictions),
          method_scope='Scalar terminal propagation from external coefficients. Native predictions supplied separately from full-field closure.'))
if __name__=='__main__':
    if sys.argv[1:]==['queue']:prepare()
    elif sys.argv[1:]==['run']:run()
    else:raise SystemExit('queue|run')
