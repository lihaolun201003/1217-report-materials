"""Posterior decomposition of fixed-FFT versus native discrepancies.
Use only archived basis responses, with no additional field propagation.
"""
from aggregate import *
import numpy as np
from kbar_post import wrap
D=P/'kbar';DIM=('fund','guided','window')
def db(p,q=1.):return -10*math.log10(float(p)/float(q))
def compare(rid,arms,done,obs):
    from verify_migration import readmon
    sys.path.insert(0,str(V/'scripts'))
    from postbeam import read_field,BFILES
    from scipy.interpolate import RegularGridInterpolator
    phase,pj=done['phase_bend_'+rid];fft,fj=done['bfit_kbar_fft_'+rid]
    plan=load(fft/'input.json');orig=S/plan['legacy'];summary=load(phase/'results.json')
    assert sha(phase/'results.json')==pj['outputs']['results.json']
    assert sha(phase/'matched_fields.npz')==summary['fields_sha256']==pj['outputs']['matched_fields.npz']
    assert sha(fft/'results.json')==fj['outputs']['results.json']
    assert sha(orig/'result.json')==plan['source_hash'][plan['legacy']+'/result.json']
    legacy=load(orig/'result.json');controls={'low':legacy,'high':load(fft/'results.json')['observations']['high']}
    low=controls['low']
    with np.load(phase/'matched_fields.npz',allow_pickle=False) as f:
        samples=f['x_um'];basis=f['basis'].reshape(3,-1)
        incident=basis@f['last_bend_input'].ravel()
        fields=np.column_stack([f[tag].ravel() for tag in ('pure_fund_output','pure_odd_output','residual_output')])
        closure=np.linalg.norm(fields.sum(axis=1)-f['recombined_output'].ravel())
    assert closure<1e-9 and abs(incident[1])<1e-8
    projected=basis@fields
    Q=np.outer(projected[0].conj(),projected[0]);G=projected.conj().T@projected;W=fields.conj().T@fields
    matrices=dict(fund=Q,guided=G,window=W)
    def evaluate(sc,phase_deg=0.,a=1.,b=1.,c=1.):
        z=np.asarray([a,b*np.exp(1j*np.deg2rad(phase_deg)),c])
        p=float(np.vdot(z,matrices[sc]@z).real)
        return db(p,low['reference'][sc])
    assert max(abs(evaluate(sc)-low[sc+'_db']) for sc in DIM)<1e-8
    result=[];detail=[];refs=[]
    xx,yy=np.meshgrid(samples,samples)
    for a in arms:
        v=obs[a['id']];loc=R/v['path'];native=readmon(loc/'out.mon')
        assert sha(loc/'out.mon')==a['monitor_hash']==v['monitor_sha256']
        ref=obs[v['reference']]
        assert ref['monitor_sha256']==v['reference_sha256']
        assert all(abs(float(v['input_'+sc])-float(ref['input_'+sc]))<1e-7 for sc in DIM)
        basis_files=load(loc/'case.json')['basis_sha256']
        aligned=[]
        for i,name in enumerate(BFILES):
            assert sha(loc/name)==basis_files[name]
            x,y,b,_=read_field(loc/name)
            m=RegularGridInterpolator((y,x),b,bounds_error=False,fill_value=0.)((yy,xx)).ravel()
            aligned.append(np.vdot(m/np.linalg.norm(m),basis[i]))
        assert min(abs(v) for v in aligned)>.995
        phase_gauge=np.angle(aligned[2]/aligned[0],deg=True)
        fftphase=wrap(summary['fft_exit_deg']+phase_gauge)
        base=dict(route_id=rid,grid='F',native_variant=a['variant'],native_id=a['id'],native_hash=a['monitor_hash'],
                  field_source=summary['fields_sha256'],transfer_replay_norm=closure,
                  native_ruler_sha=v['reference_sha256'],mode_overlap_min=min(abs(v) for v in aligned),phase_gauge_deg=phase_gauge)
        for sc in DIM:
            current=float(v[sc+'_db']);ruler=db(v['ref_'+sc],ref['input_'+sc])
            for carrier,info in controls.items():
                model_ruler=db(info['reference'][sc])
                raw=db(info['sample'][sc])-db(v['end_'+sc],v['input_'+sc])
                norm=-db(v['input_'+sc],ref['input_'+sc])
                gap=info[sc+'_db']-current
                assert abs(raw+ruler-model_ruler+norm-gap)<1.e-8
                refs.append(dict(**base,scope=sc,fft_variant=carrier,nominal_z_um=info['sample']['length_um'],
                         native_z_um=float(v['z_end_um']),native_straight_db=ruler,fft_straight_db=model_ruler,
                         raw_contribution_db=raw,ruler_contribution_db=ruler-model_ruler,normalization_db=norm,
                         fft_minus_native_db=gap,residual_without_ruler_db=gap-ruler+model_ruler))
        edge=summary['s1_um'];idx=np.searchsorted(native[:,0],edge);allrows=[]
        for j in (idx-1,idx):
            z,p0,pw,px,py,arg0,argx,argy=native[j]
            assert abs(z-edge)<=.500001 and 0<=px<1.e-6 and py>1.e-5
            nativephase=wrap(argy-arg0+float(a['slope_deg_per_um'])*(edge-z))
            delta=wrap(nativephase-fftphase)
            A=math.sqrt(p0)/abs(incident[0]);B=math.sqrt(py)/abs(incident[2])
            residue=summary['incident_residual']
            for sc in DIM:
                r=next(t for t in refs if t['native_id']==a['id'] and t['scope']==sc and t['fft_variant']=='low')
                ruler=r['ruler_contribution_db'];actual=float(v[sc+'_db'])
                L00=evaluate(sc);L01=evaluate(sc,delta);L10=evaluate(sc,0,A,B);L11=evaluate(sc,delta,A,B)
                pe=.5*(L00-L01+L10-L11);amp=.5*(L00-L10+L01-L11);tail=L11-actual-ruler
                assert abs((L00-actual)-pe-amp-tail-ruler)<1e-10
                row=dict(**base,scope=sc,edge_z_um=edge,measured_z_um=z,distance_um=z-edge,native_row=j,
                    fft_exit_phase_deg=fftphase,native_aligned_phase_deg=nativephase,native_minus_fft_phase_deg=delta,
                    native_fund=p0,native_oddX=px,native_oddY=py,native_window=pw,
                    native_outside_three=pw-p0-px-py,fft_residual=residue,edited_input_power=p0+py+residue,
                    ratio_fund=A,ratio_oddY=B,raw_fft_low_db=L00,native_db=actual,phase_only_db=L01,
                    amplitudes_only_db=L10,amplitudes_and_phase_db=L11,
                    original_gap_db=L00-actual,after_phase_gap_db=L01-actual,after_amplitude_phase_gap_db=L11-actual,
                    phase_contribution_db=pe,amplitude_contribution_db=amp,tail_residual_db=tail,
                    ruler_contribution_db=ruler,residual_removal_sensitivity_db=evaluate(sc,delta,A,B,0)-L11,
                    field_unchanged_except_two_coefficients=True)
                allrows.append(row);detail.append(row)
        for sc in DIM:
            q=[r for r in allrows if r['scope']==sc];assert len(q)==2
            best=min(q,key=lambda r:abs(r['distance_um']))
            result.append(dict(**best,
                 station_phase_spread_deg=abs(wrap(q[1]['native_minus_fft_phase_deg']-q[0]['native_minus_fft_phase_deg'])),
                 station_substitution_spread_db=abs(q[1]['amplitudes_and_phase_db']-q[0]['amplitudes_and_phase_db']),
                 phase_only_both_within005=all(abs(a['after_phase_gap_db'])<=EPS for a in q),
                 adjusted_both_within005=all(abs(a['after_amplitude_phase_gap_db'])<=EPS for a in q)))
    return result,detail,refs
def update(n,done):
    allrows=readq(D/'measurements.csv')
    keep=[a for a in allrows if a['route_id'] in ('209','421') and a['solver']=='BeamPROP_2026']
    if not keep:return
    stamp=dict(code=sha(Path(__file__)),inputs={a['id']:a['monitor_hash'] for a in keep},source=sha(P/'kbar_post.py'))
    tracker=D/'prefix_processed.json'
    if tracker.exists() and load(tracker)==stamp and (D/'prefix_summary.csv').exists():return
    obs={v['id']:v for v in n}
    keys=[];history=[];rulers=[]
    for rid in ('209','421'):
        q=[a for a in keep if a['route_id']==rid]
        if q and 'bfit_kbar_fft_'+rid in done and 'phase_bend_'+rid in done:
            a,b,c=compare(rid,q,done,obs);keys.extend(a);history.extend(b);rulers.extend(c)
    if keys:
        table(D/'prefix_summary.csv',keys);table(D/'prefix_stations.csv',history);table(D/'reference_decomposition.csv',rulers)
        save(tracker,stamp)
if __name__=='__main__':
    from reduce import done
    update(native(),done())
