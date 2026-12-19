"""Denominator-only control of the independent 3-D scalar split-step propagator.
The index law, carrier-free physical potential numerator and initial modal shapes
remain fixed. This experiment does not convert a paraxial calculation to Helmholtz.
The historical F low case is reused after checksum and complex-prefix replay.
"""
from pathlib import Path
import os,sys,math,json
sys.dont_write_bytecode=True
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from prepare_migration import P,R,S,V,sha,queue
sys.path.insert(0,str(R/'17_AUTOMATION'))
from record import load,save
D=P/'kbar'
def prepare():
    from prepare_kbar import SOURCES,N,frozen
    plan=load(D/'predictions.json')
    jobs=[]
    for i,rid in enumerate(('118','610','209','421')):
        mixed=rid in ('118','610');d=D/('fft_'+rid);d.mkdir(exist_ok=True)
        z=SOURCES[rid];a=load(z/'case.json')
        assert sha(z/'case.json')==plan['sources'][rid]['case_sha']
        body=dict(route=rid,mode='straight' if mixed else 'bend',nref=N,source=z.relative_to(R).as_posix(),
             lock_sha=sha(D/'predictions.json'),field_sha=sha(V/'scripts/field.py'),driver_sha=sha(P/'kbar_fft_v1.py'),
             basis_folder=(P/'jobs/v_even').relative_to(R).as_posix())
        if not mixed:
            leg=load(P/'phase'/rid/'input.json')
            assert leg['field_source_sha256']==body['field_sha']
            hist=S/leg['fft_folder']
            for f in ('input.json','result.json','trace.npz'):
                assert sha(hist/f)==leg['originals'][(hist/f).relative_to(S).as_posix()]
            body.update(legacy=leg['fft_folder'],source_hash=leg['originals'])
        frozen(d/'input.json',body)
        job=dict(id='bfit_kbar_fft_'+rid,cmd=['python','-B','../../kbar_fft.py','run'],cwd=d.relative_to(R).as_posix(),
           lane='num',group='kbar05fft',limit=2,priority=11.20+i*.001,timeout=3600,threads=1,ram=288,
           expects=['results.json','trace.npz'],deps=[])
        jobs.append(job)
    queue(P/'72_kbar_fft.queue.jsonl',jobs)
def run():
    d=Path.cwd();assert d.parent==D
    v=load(d/'input.json');rid=v['route'];plan=load(D/'predictions.json')
    assert sha(D/'predictions.json')==v['lock_sha'] and sha(V/'scripts/field.py')==v['field_sha']
    assert sha(P/'kbar_fft_v1.py')==v['driver_sha'] and v['nref']==plan['nref']
    own=sha(Path(__file__))
    sys.path.insert(0,str(V/'scripts'))
    import numpy as np
    from scipy import fft
    from field import basis,Config
    from postbeam import read_field,BFILES
    src=R/v['source'];job=load(src/'case.json')
    assert sha(src/'case.json')==plan['sources'][rid]['case_sha']
    mixed=v['mode']=='straight'
    spread=next(q for q in plan['calculations'] if q['route_id']==rid)
    if mixed:
        cfg=Config(dx=.25,ds=1.,half=24,cap=8,damp=.09,lead=0)
        segments=[[spread['sample_um'],0.,0.]]
        assert abs(segments[0][0]-job['settings']['length_um'])<1e-9
    else:
        hist=S/v['legacy']
        for name in ('input.json','result.json','trace.npz'):
            assert sha(hist/name)==v['source_hash'][(hist/name).relative_to(S).as_posix()]
        raw=load(hist/'input.json');reference=load(hist/'result.json')
        cfg=Config(**raw['options'])
        assert reference['trace_sha256']==sha(hist/'trace.npz')
        old=np.load(hist/'trace.npz')['trace']
        center=len(raw['sequence'])//2
        assert len(raw['sequence']) in (3,5) and raw['sequence'][center][1:]==[0.,0.]
        assert abs(raw['sequence'][center][0]-spread['sample_um'])<1.e-8
        segments=[[cfg.lead,0,0],*raw['sequence'],[cfg.lead,0,0]]
        assert np.max(abs(np.asarray(job['sequence'])-np.asarray(raw['sequence'])))<1.e-7
    assert cfg.no==1.5 and cfg.law=='metric'
    x,n2,modes,kin,absorb,meta=basis(cfg)
    flat=modes.reshape(3,-1)
    assert meta['eigen_residual']<1.e-8
    if mixed:
        g=job['details'];r=R/v['basis_folder']
        assert sha(src/'incident.dat')==g['incident_sha256']
        signs=[]
        for i,name in enumerate(BFILES):
            assert sha(r/name)==job['basis_sha256'][name]
            u,w,F,_=read_field(r/name)
            signs.append(np.sign(np.sum(F*[1,u[None,:],w[:,None]][i]))*np.sign(np.sum(modes[i]*[1,x[None,:],x[:,None]][i])))
        px=g.get('target_oddX',max(0.,1.-g['target_oddY']-g['expected_fund']))
        power=np.array([g['expected_fund'],px,g['target_oddY']])
        assert abs(sum(power)-1.)<1e-6
        c=np.sqrt(power/sum(power))*np.array(signs)*np.exp(1j*np.deg2rad([0.,g['relative_x_deg'],g['target_phase_y_deg']]))
        initial=(c@flat).reshape(n2.shape)
    else:initial=modes[0].astype(complex)
    k=2*math.pi/cfg.wave
    def evolve(segments,index):
        f=initial.copy();z=0.;out=[];steps=0
        def collect(s):
            a=flat@f.ravel();powers=abs(a)**2;pw=np.vdot(f,f).real
            assert np.isfinite(a).all() and powers.sum()<=pw+1.e-9 and pw<=1.+5.e-9
            out.append([s,*powers,pw,*a.real,*a.imag])
        collect(0.)
        B=k*index;generator=kin*(cfg.no/index)
        free0=np.exp(1j*generator*cfg.ds)
        for L,kx,ky in segments:
            g=kx*x[None,:]+ky*x[:,None]
            pot=(k*k*(n2*(1-g)**2-cfg.no**2)+(kx*kx+ky*ky)*.25)/(2*B)
            cnt=int(L/cfg.ds)
            for ds,N in [(cfg.ds,cnt),(L-cnt*cfg.ds,1)]:
                if ds<1.e-10 or N<=0:continue
                half=np.exp((1j*pot-absorb)*(ds*.5));both=half**2
                free=free0 if ds==cfg.ds else np.exp(1j*generator*ds)
                f*=half
                for j in range(N):
                    f=fft.fft2(f,overwrite_x=True,workers=1)
                    f*=free
                    f=fft.ifft2(f,overwrite_x=True,workers=1)
                    if (j+1)%round(25/ds)==0 and j<N-1:
                        f0=f;f=f*half
                        collect(z+(j+1)*ds)
                        f=f0
                    f*=half if j==N-1 else both
                steps+=N;z+=ds*N
            collect(z)
        assert abs(z-sum(s[0] for s in segments))<1.e-6
        line=np.asarray(out)
        return line,dict(length_um=z,steps=steps,fund=float(line[-1,1]),guided=float(sum(line[-1,1:4])),window=float(line[-1,4]))
    data={};reports={}
    if mixed:
        data['low'],s=evolve(segments,plan['nref']['low']);reports['low']=dict(sample=s)
    else:
        low=np.delete(old,1,axis=1)
        assert low.shape[1]==11
        replay,_=evolve(segments[:center+1],plan['nref']['low'])
        assert len(replay)<=len(low) and replay.shape[1]==low.shape[1]
        err=float(np.max(abs(replay-low[:len(replay)])))
        assert err<1.e-9,err
        data['low']=low
        reports['low']=dict(**{k:reference[k] for k in ('fund_db','guided_db','window_db')},
              source_sha=reference['trace_sha256'],prefix_complex_error=err,source='verified historical replay prefix')
    data['high'],s=evolve(segments,plan['nref']['high'])
    reports['high']=dict(sample=s)
    if not mixed:
        data['high_ref'],a=evolve([[z[0],0.,0.] for z in segments],plan['nref']['high'])
        assert s['steps']==a['steps']
        reports['high'].update(reference=a,**{k+'_db':-10*math.log10(s[k]/a[k]) for k in ('fund','guided','window')})
    np.savez_compressed(d/'trace.npz',**data)
    save(d/'results.json',dict(route_id=rid,control='denominator-only',cfg=vars(cfg),lock=v['lock_sha'],
       trace_sha=sha(d/'trace.npz'),source_sha=v['field_sha'],worker_sha=own,original_sha=v['driver_sha'],reference_neff=v['nref'],
       signs=list(map(float,signs)) if mixed else None,observations=reports,
       basis_residual=float(meta['eigen_residual']),segments=segments,columns='s pf px py pw rf rx ry if ix iy'))
if __name__=='__main__':
    if sys.argv[1:]==['queue']:prepare()
    elif sys.argv[1:]==['run']:run()
    else:raise SystemExit('queue|run')
