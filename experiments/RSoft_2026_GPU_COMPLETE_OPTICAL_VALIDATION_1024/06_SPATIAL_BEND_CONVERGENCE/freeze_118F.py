"""Late-registered prediction. Executed only once while whole_Z1778_118_F is running.
No output file of the target may be read here. The only direct F observations used
are the completed short equal-launch beat measurement and the independent straight ruler.
"""
from aggregate import *
import numpy as np
from datetime import datetime,timezone
import sqlite3
from beat118_joint import wrap,transfer,loss,D,T,readmon
FOLDER=D/'locked_F'
TARGET='bpm_whole_Z1778_118_F'
def process():
    with sqlite3.connect((R/'17_AUTOMATION/jobs.sqlite').as_uri()+'?mode=ro',uri=True) as db:
        status,t0,t1=db.execute("select state,start,end from jobs where id=?",(TARGET,)).fetchone()
    assert status=='RUNNING' and t0 and not t1
    return dict(state=status,start_epoch=t0)
def predict():
    assert not (FOLDER/'lock.json').exists()
    before=process()
    m=B/'jobs'/'whole_Z1778_118_F';q=load(m/'case.json')
    assert q['id']==TARGET and q['tier']=='F' and q['reference']=='bpm_ruler_route_F'
    sources=[m/'case.json',m/'design.ind',B/'phase118/beat_variation.csv',T/'32/modal_response.csv',
             B/'reference_audit/predictions.csv',D/'launch.csv',D/'stations.csv',P/'beat118_joint.py',Path(__file__)]
    ruler=next(q for q in read(P/'native_2026.csv') if q['id']=='bpm_ruler_route_F')
    rf=R/ruler['path']/'out.mon'
    assert sha(rf)==ruler['monitor_sha256'] and ruler['status']=='PARTIALLY_VALIDATED'
    x=readmon(rf);end=round(q['settings']['length_um']/.5)*.5
    j=int(np.searchsorted(x[:,0],end));assert end==x[j,0]==150210.
    rulerF={'fund':loss(x[j,1],x[0,1]),'guided':loss(x[j,[1,3,4]].sum(),x[0,[1,3,4]].sum())}
    assert max(abs(v) for v in rulerF.values())<.005
    data={r['label']:r for r in read(D/'launch.csv')}
    assert 'BP2026_F' not in data
    A=data['BP2020.03_M'];U=data['BP2020.03_U']
    old={q['station']:q for q in read(D/'stations.csv') if q['label']=='BP2020.03_M'}
    beat={q['tier']:q for q in read(B/'phase118/beat_variation.csv') if q['id'].startswith('bpm_tail_r118_MM_A_')}
    for key in ('F','M','U'):
        a=beat[key];assert a['status']=='PARTIALLY_VALIDATED' and a['incident_sha256']==beat['M']['incident_sha256']
    stations=[old[k] for k in ('first_straight_in','first_straight_out','bridge_out','common_cut')]
    L3,L4,L5=np.diff([float(z['z_um']) for z in stations])
    def pol(deg):return np.exp(1j*np.deg2rad(deg))
    def ratio(z):return math.sqrt(float(z['oddY'])/float(z['fund']))*pol(float(z['phase_y_deg']))
    entry,leave,terminal=[ratio(z) for z in stations[1:]]
    response=np.zeros((3,3),complex)
    for r in read(T/'32/modal_response.csv'):
        if r['target']=='118' and r['history']=='MM' and r['method']=='root':
            response[int(r['output_mode']),int(r['input_mode'])]=complex(float(r['real']),float(r['imag']))
    assert .97<np.linalg.norm(response,2)<1.0000001
    pre={k:float(A[k]) for k in ('cut_0','cut_y')}
    assert abs(float(A['cut_um'])-float(stations[-1]['z_um']))<1.e-8
    archive=[v for v in read(B/'reference_audit/predictions.csv') if v['seq_key']==q['sequence_sha256']]
    fee=sum(float(segment[0]) for segment in q['sequence'])*.000005
    forecasts=[];states=[]
    for trial in ('F','U'):
        ruler_target=rulerF if trial=='F' else {t:float(U[t+'_ruler_db']) for t in SC}
        for model,metric in [('last_straight','phase_slope_deg_per_um'),('both_straights','phase_slope_deg_per_um'),
                             ('affine_arc','phase_slope_deg_per_um'),('affine_trim','trimmed_slope_deg_per_um')]:
            base=float(beat['M'][metric]);delta=float(beat[trial][metric])-base
            da=delta*L3;db=delta*L5
            bridge=1.+0j
            if model.startswith('affine_'):
                bridge=1.+(pol(da)-1.)*pol(base*L4)*entry/leave
            elif model=='both_straights':bridge=pol(da)
            changed=terminal*bridge*pol(db)
            # Hold the M pre-cut guided sum. Transfer ratio from Y to fundamental retains this sum.
            p0=float(A['cut_guided'])/(1+abs(changed)**2)
            after=dict(cut_0=p0,cut_y=abs(changed)**2*p0)
            phase=float(np.angle(changed,deg=True))
            item=dict(target=trial,model=model,primary=model=='affine_arc',slope=metric,delta_slope=delta,
                      phase_first_deg=da,phase_last_deg=db,bridge_change_deg=np.angle(bridge,deg=True),bridge_factor=abs(bridge),
                      forecast_y_deg=phase,forecast_y_power=after['cut_y'],forecast_fund=p0,cut_um=float(A['cut_um']))
            states.append(item)
            for sc in SC:
                diff=transfer(response,after,phase,sc)-transfer(response,pre,float(A['Y_at_cut_deg']),sc)
                front=loss(p0,pre['cut_0']) if sc=='fund' else 0.
                blank=float(A[sc+'_ruler_db'])-ruler_target[sc]
                expected=float(A[sc+'_excess_db'])+front+diff+blank
                forecasts.append(dict(target=trial,scope=sc,model=model,primary=model=='affine_arc',pre_db=front,tail_db=diff,
                       ruler_correction_db=blank,predicted_excess_db=expected,propagation_db=fee,total_db=expected+fee))
        for sc in SC:
            for method in ('frozen_M','fixed','variable','independent_fft'):
                if method=='frozen_M':v=float(A[sc+'_excess_db'])
                elif method=='independent_fft':v=float(data['FFT_'+trial][sc+'_excess_db'])
                else:v=float(next(u[sc+'_db'] for u in archive if u['model']==method and u['grid']==trial))
                forecasts.append(dict(target=trial,scope=sc,model=method,primary=False,predicted_excess_db=v,propagation_db=fee,total_db=v+fee))
    FOLDER.mkdir(exist_ok=True)
    table(FOLDER/'predictions.csv',forecasts);table(FOLDER/'states.csv',states)
    evidence=[]
    for v in (*data.values(),*old.values()):
        evidence.append({k:v[k] for k in ('label','source')})
    table(FOLDER/'calibration.csv',[r for r in data.values()]);table(FOLDER/'stations.csv',list(old.values()))
    table(FOLDER/'slopes.csv',[beat[x] for x in ('M','F','U')])
    after=process();assert before==after
    summary=dict(target=TARGET,before=before,after=after,registered=datetime.now(timezone.utc).isoformat(),phase='RUNNING before terminal result',
       preregistration='late. M and U direct results already known, plus independent F and two short controls. No target monitor, terminal field or target progress used to fit F.',
       tolerance_db=EPS,scopes=list(SC),primary='affine_arc',terminal_transfer='same 32nd-order square-root transfer, M-calibrated differential response',
       held_out='F only',negative_control='unchanged M',reference_sha=sha(rf),ruler_row=j,ruler_db=rulerF,
       observed_old=META(A),observed_controls=evidence,source={f.relative_to(R).as_posix():sha(f) for f in sources},
       files={p.name:sha(p) for p in FOLDER.glob('*.csv')},angles='Y phase relative to fundamental in degrees, z=146221 um',
       conditions='Nominal M and F have the same transverse pitch, half-width and source. U is a retrospective grid challenge. Hold pre-cut guided power and use two measured straight slopes. Across the 62 um arc retain M generated ratio and propagate only the input perturbation with the M straight slope. No fit to the target or U.',
       interpretation='This is an after-start physical extrapolation. M and U use a different native release. The propagation charge is applied once to the physical length only.')
    save(FOLDER/'lock.json',summary)
def META(A):return {k:A[k] for k in ('label','cut_um','cut_0','cut_y','cut_guided','Y_at_cut_deg','fund_excess_db','guided_excess_db','source')}
if __name__=='__main__':predict()
