"""Endpoint-preserving nominal replay plus explicitly non-routed test sweeps.
Vary only the inner straight, without perturbing bend matrices. The F solutions
are compared at zero change and at the equivalent *measured* phase delay. The
latter is a diagnostic of sensitivity and never a corrected observation.
"""
from phasecheck import *
import psutil
OUT=ME/'phase_cases'
def targets():
    planned=cread(CV/'adaptive/disagreements.csv')
    data=jread(G/'centerlines.json')
    by=[q for q in planned if q['check_C_U']=='True']
    assert len(by)==4
    for q in by:
        h=q['id'];d=data[h]
        t=d['analytic'][2];seq=d['sequence']
        assert t['kind']=='line3' and len(seq)==5 and seq[2][0]>20000.
        assert np.max(abs(np.array(seq)[:,1]))<1.e-12
        yield h,d
def scan_selected():
    cfg=LEVELS['F']
    q=S/'queues'/'phase_cases';q.mkdir(parents=True,exist_ok=True)
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    for i,(h,d) in enumerate(targets()):
        seq=d['sequence'];key=uid([seq,sha(Path(__file__).with_name('phasecheck.py')),sha(Path(__file__).with_name('field.py')),str(cfg)])
        target=OUT/(h+'.csv')
        chk=OUT/(h+'.json')
        if chk.exists():
            v=jread(chk);assert v['case']==key and v['hash']==sha(target);continue
        t=time.monotonic()
        samples=[]
        for straight in (False,True):
            raw=S/'phase_cases'/key[:16]/('ref.npy' if straight else 'sample.npy')
            if not raw.exists():
                while psutil.virtual_memory().available/2**30<1.38 or psutil.cpu_percent(interval=.45)>90 or (q/'pause').exists():
                    time.sleep(15)
                raw.parent.mkdir(parents=True,exist_ok=True)
                jwrite(q/'checkpoint.json',dict(utc=utc(),completed=i,total=4,active=[h,straight],failed=[]))
                block=scan(seq,2,cfg,straight)
                np.save(raw.with_suffix('.part.npy'),block)
                replace_ready(raw.with_suffix('.part.npy'),raw)
            samples.append(np.load(raw))
        sample,ref=samples
        assert sample.shape==ref.shape==(301,5)
        y=db(sample[:,1:3],ref[:,1:3])
        original=jread(S/'field'/h/'F'/'result.json')
        err=np.max(abs(y[150]-np.array([original['fund_db'],original['guided_db']])))
        assert err<2.e-8,(h,err)
        rows=[dict(id=h,change_in_line_um=p[0],line_length_um=seq[2][0]+p[0],
                 sample_fund=p[1],sample_guided=p[2],sample_x=p[3],sample_y=p[4],
                 ref_fund=r[1],ref_guided=r[2],fund_db=v[0],guided_db=v[1]) for p,r,v in zip(sample,ref,y)]
        cwrite(target,rows)
        info=dict(id=h,case=key,unperturbed_max_replay_error_db=err,n=len(rows),fund_range_db=np.ptp(y[:,0]),guided_range_db=np.ptp(y[:,1]),
                  fund_min_db=min(y[:,0]),fund_max_db=max(y[:,0]),elapsed_s=round(time.monotonic()-t,2),hash=sha(target))
        jwrite(chk,info)
        print(utc(),h,'replay',err,'range',np.ptp(y,axis=0),flush=True)
    jwrite(q/'checkpoint.json',dict(utc=utc(),completed=4,total=4,failed=[],active=[]))
def compare_selected(final):
    bp=cread(NR/'beam_pairs.csv')
    out=[]
    for h,r in targets():
        p=OUT/(h+'.csv')
        if not p.exists():
            assert not final
            continue
        pts=cread(p);d=r['analytic'][2];start=d['s0_mm']*1000;end=d['s1_mm']*1000.
        m=np.load(S/'field'/h/'F'/'trace.npz')['trace']
        q=m[(m[:,0]>=start+200)&(m[:,0]<=end)]
        a,b,err=fit(q[:,0],(q[:,8]+1j*q[:,11])/(q[:,6]+1j*q[:,9]))
        assert 350<b<430 and err<.08 and np.median(q[:,4])>1.e-5
        delta=np.array([float(p['change_in_line_um']) for p in pts])
        for src in bp:
            if src['id']!=h or src['tier'] not in ('M','F','U','C','X','Z','wide'):continue
            x=read_monitor(S/src['path'])
            v=x[(x[:,0]>=start+200)&(x[:,0]<=end)]
            aa,bb,ee=fit(v[:,0],np.exp(1j*np.deg2rad(v[:,7]-v[:,5])))
            ok=350<bb<430 and ee<.08 and np.median(v[:,4])>1.e-5 and a*aa>0
            slip=(aa-a)*(end-start)
            shift=slip/a
            effective=(shift+b/2)%b-b/2
            for mode in ('fund','guided'):
                y=np.array([float(t[mode+'_db']) for t in pts])
                true=float(src[mode+'_db'])
                adj=np.interp(effective,delta,y) if ok else None
                out.append(dict(id=h,tier=src['tier'],mode=mode,valid_fit=bool(ok),line_mm=.001*(end-start),beam_beat_um=bb,fftF_beat_um=b,
                      beam_rms_rad=ee,fftF_rms_rad=err,slip_deg=np.degrees(slip),equivalent_shift_um=shift,modulo_shift_um=effective,
                      nominal_native_db=true,nominal_fftF_db=y[150],delta_before_db=y[150]-true,
                      phase_equivalent_estimate_db=adj,delta_after_db=(adj-true) if ok else None,min_db=min(y),max_db=max(y),range_db=np.ptp(y),
                      monitor_sha=src['monitor_sha256'],scan_sha=sha(p)))
                if src['tier']=='M' and mode=='fund':print(h,np.round([np.degrees(slip),effective,y[150]-true,adj-true],6) if ok else 'poor fit')
    if final:
        # The catalogue expansion added both upper levels to all four
        # diagnostic curves. Wide controls exist for the two largest residuals.
        check=cread(CV/'adaptive/disagreements.csv')
        keys={(v['id'],t,s) for v in check if v['check_C_U']=='True'
              for t in [*'CMFUXZ',*(['wide'] if v['check_X_wide']=='True' else [])] for s in ('fund','guided')}
        assert len(keys)==len(out)==52
        assert {(r['id'],r['tier'],r['mode']) for r in out}==keys and all(r['valid_fit'] for r in out)
    if out:cwrite(OUT/'phase_diagnosis.csv',out)
if __name__=='__main__':
    if '--run' in sys.argv:scan_selected()
    compare_selected('--final' in sys.argv)
