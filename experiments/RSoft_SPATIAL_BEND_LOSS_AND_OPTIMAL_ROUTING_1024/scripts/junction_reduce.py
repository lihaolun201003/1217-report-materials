"""Quantify curvature sensitivity without silently completing missing directions."""
from event_trace import *
import argparse
OUT=D/'curvature_panel'
def key(r):return r['board'],int(r['event']),r['arm']
def snapshot():
    d=defaultdict(dict)
    for p in (S/'junction4').glob('*.json'):
        if p.name.endswith('.error.json'):continue
        a=jread(p)
        r=a['result'];d[key(r)][r['tier']]=r
    return d
def full():
    d=defaultdict(dict)
    for row in cread(OUT/'quartets.csv'):
        r={k:(float(v) if k.endswith(('_db','_power','_um','_deg','_inv')) else v) for k,v in row.items()}
        t=r['tier'];g=key(r)
        assert t not in d[g]
        d[g][t]=r
        for sc in [*SCOPES,'window']:
            p=[r[sc+'_'+t+'_power'] for t in ['arc','isolated','tangent','straight']]
            direct=-10*math.log10(p[0]*p[3]/(p[1]*p[2]))
            assert abs(direct-r[sc+'_delta_db'])<1e-12
    assert Counter(t for z in d.values() for t in z)=={'M':4680,'F':508,'W':157,'U':14}
    return d
def comparisons(d):
    checks=[]
    for r in cread(D/'curved/directional_check.csv'):
        if r['valid_tilt']!='True' or r['curve']!='True' or float(r['span_um'])!=26. or float(r['dz_um'])!=.35:continue
        src=int(r['source']);k=r['scope'];side={723:'a',743:'b'}[src]
        tier={.25:'F',.175:'U'}[float(r['dx_um'])]
        row=d['G4',581,side][tier]
        assert int(row['source'])==src
        # Native .ind uses lab z, exact 3-D arc source. FFT uses primary arc
        # length. Preserve this small discrepancy, never call it identical.
        checks.append(dict(incident=src,tier=tier,scope=k,scalar_step_um=row['step'],bpm_step_um=r['dz_um'],
             bpm_db=r['through_db'],scalar_db=row[k+'_arc_db'],diff_db=row[k+'_arc_db']-float(r['through_db']),
             native_shift_last10um_db=r['last_10_um_db'],bpm_sha256=r['active_sha']))
    assert len(checks)==8
    cwrite(OUT/'native_overlap.csv',checks)
def calc(d,strict):
    geo={key(r):r for r in cread(OUT/'applicability.csv')}
    if strict:assert {i for i,v in geo.items() if v['status']=='in_domain'}==set(d)
    with gzip.open(D/'event_charges.csv.gz','rt',encoding='utf-8-sig') as f:
        z={(r['board'],int(r['event']),r['source_arm']):r for r in csv.DictReader(f) if r['source_arm']}
    assert len(z)==len(geo)==5098 and z.keys()==geo.keys()
    circ=[];results=[];unqualified=[];tails=[]
    for i,x in sorted(d.items()):
        g=geo[i];v=z[i];assert g['source']==v['source'] and g['shape']==v['ordered']
        for sc in SCOPES:
            k=sc+'_delta_db'
            y=x['M'][k];b=float(v[sc+'_db']);control={a:c[k] for a,c in x.items()}
            fine='U' if 'U' in x else 'F' if 'F' in x else 'M'
            h=control[fine]
            row=dict(board=g['board'],event=g['event'],source=g['source'],neighbor=g['neighbor'],arm=g['arm'],shape=g['shape'],
                     bin=g['bin'],theta_deg=g['theta_deg'],scope=sc,tier=fine,nominal_charge_db=b,
                     **{t+'_delta_db':w for t,w in control.items()},adopted_delta_db=h,abs_delta_db=abs(h),
                     anchor_arc_db=x[fine][sc+'_arc_db'],anchor_tangent_db=x[fine][sc+'_tangent_db'],
                     arc_minus_nominal_db=x[fine][sc+'_arc_db']-b,
                     abs_peak_change_db=max(abs(w) for w in control.values()),
                     MF_db=control['F']-y if 'F' in control else None,MW_db=control['W']-y if 'W' in control else None,
                     FU_db=control['U']-control['F'] if 'F' in x and 'U' in x else None)
            circ.append(row)
    for b in ['G4','variable_radius']:
        for sc in SCOPES:
            rays=[r for r in circ if r['scope']==sc and r['board']==b]
            if not rays:continue
            for a in ['all',*BUCKETS]:
                rows=[r for r in rays if a=='all' or r['bin']==a]
                if not rows:continue
                applicable=[k for k,v in geo.items() if v['board']==b and (a=='all' or v['bin']==a)]
                nline=sum(geo[k]['status']=='line_line' for k in applicable)
                total=sum(float(z[k][sc+'_db']) for k in applicable)
                val=np.array([r['adopted_delta_db'] for r in rows])
                vmax=rows[np.argmax(abs(val))]
                report=dict(board=b,scope=sc,bin=a,evaluated=len(rows),line_only=nline,
                     uncovered=len(applicable)-nline-len(rows),total_directions=len(applicable),
                     sensitivity_signed_db_per_channel=val.sum()/1024,sensitivity_abs_db_per_channel=abs(val).sum()/1024,
                     covered_charge_db_per_channel=sum(r['nominal_charge_db'] for r in rows)/1024,
                     all_charge_db_per_channel=total/1024,negative_count=int((val<0).sum()),positive_count=int((val>0).sum()),
                     abs_gt_005=int((abs(val)>.005).sum()),mean_abs_db=abs(val).mean(),p95_abs_db=np.quantile(abs(val),.95),
                     max_abs_db=max(abs(val)),peak_event=vmax['event'],peak_src=vmax['source'])
                for col in ['MF','MW','FU']:
                    y=[abs(r[col+'_db']) for r in rows if r[col+'_db'] is not None]
                    report[col+'_n']=len(y)
                    if y:report[col+'_max_db']=max(y);report[col+'_mae_db']=np.mean(y)
                results.append(report)
                if a=='all':
                    print(b,sc,len(rows),'sum /1024',np.round([val.sum()/1024,abs(val).sum()/1024],6),'peak',vmax['event'],vmax['source'],round(vmax['adopted_delta_db'],6))
                    tails.extend(sorted(rows,key=lambda r:-abs(r['adopted_delta_db']))[:12])
    if not strict:return results
    for i,v in geo.items():
        if v['status'] in ('in_domain','line_line'):continue
        unqualified.append({**v,**{s+'_nominal_db':z[i][s+'_db'] for s in SCOPES}})
    assert len(unqualified)==48
    comparisons(d)
    cwrite(OUT/'excluded.csv',unqualified)
    cwrite(OUT/'directional_changes.csv',circ)
    cwrite(OUT/'summary.csv',results)
    cwrite(OUT/'largest.csv',tails)
    # Use the largest observed differential in each angle stratum as a
    # dedicated stress scenario for the curve-dependent part of an incidence.
    # No replacement of the charge or inference of a probability distribution.
    sensitivity=[]
    for sc in SCOPES:
        for a in BUCKETS:
            y=[r for r in circ if r['scope']==sc and r['bin']==a]
            q=max(y,key=lambda r:r['abs_peak_change_db'])
            sensitivity.append(dict(bin=a,scope=sc,observed_direction_count=len(y),observed_max_db=q['abs_peak_change_db'],
                 board=q['board'],event=q['event'],source=q['source'],n_observed_directions_above_005=sum(r['abs_peak_change_db']>.005 for r in y)))
    cwrite(OUT/'curve_pressure.csv',sensitivity)
    return results
if __name__=='__main__':
    partial='--partial' in sys.argv
    calc(snapshot() if partial else full(),not partial)
