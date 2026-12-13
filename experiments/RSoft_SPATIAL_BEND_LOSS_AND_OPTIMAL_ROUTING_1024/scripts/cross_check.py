"""Disjoint controls for the crossing budget. No credit for reflected power,
odd modes, or a receiver not actually measured in the corresponding solve.
"""
from common import *
from collections import defaultdict
from postbeam import NR
ANG=NR/'planar_crossing'
BPM=ANG/'file_mode'
FW=ANG/'fullwave_file'
CUR=ANG/'curved'
def direct(angular,final=False):
    from postbeam import CV,read_monitor
    root=CV/'solver_selection'
    gate=jread(root/'solver_gate.json')
    assert gate['alias_identical_to_omission'] and gate['max_powers_delta_with_direct']>0
    checks=[];error=defaultdict(list)
    for path in sorted(root.glob('observations_*.csv')):
        rows=cread(path)
        runs=cread(path.with_name(path.name.replace('observations_', 'runs_')))
        refs={r['monitor_sha']:r for r in runs if r['case']=='reference'}
        by={(r['mode'],float(r['case'])):r for r in rows}
        assert len(by)==len(rows)
        for (mode,a),d in sorted(by.items()):
            if mode!='Direct':continue
            left=by['ADI',a]
            axes=('dx','dz','pad','length_um','steps','nxy')
            assert all(left[k]==d[k] for k in axes)
            assert d['kstep']=='True' and left['kstep']=='False'
            # Check propagation and reference independently, at identical stations.
            for test in (left,d):
                ref=refs[test['ref_sha']]
                assert test['mode']==ref['mode'] and ref['kstep']==test['kstep']
                q=S/test['local_dir'];p=S/ref['local_dir']
                assert sha(q/'out.mon')==test['monitor_sha'] and sha(p/'out.mon')==test['ref_sha']
                assert (b'wa_solve = PADE_DIRECT' in (q/'design.ind').read_bytes())==(test['mode']=='Direct')
                x=read_monitor(q);y=read_monitor(p)[:len(x)]
                assert x[0,1]>.9999 and y[0,1]>.9999 and np.max(abs(x[:,0]-y[:,0]))<1.e-7
                for scope,cols in [('fund',[1]),('guided',[1,3,4])]:
                    ratio=x[-1,cols].sum()/x[0,cols].sum()*y[0,cols].sum()/y[-1,cols].sum()
                    assert abs(-10*np.log10(ratio)-float(test[scope+'_db']))<2.e-10
            for scope in ['fund','guided']:
                k=scope+'_db'
                diff=float(d[k])-float(left[k])
                assert abs(diff-float(d[scope+'_minus_ADI_db']))<1.e-10
                tail=max(float(t[scope+'_tail_db']) for t in (left,d))
                pressure=abs(diff)+tail
                error[scope,a].append(pressure)
                checks.append(dict(angle_deg=a,scope=scope,dx_um=d['dx'],dz_um=d['dz'],pad_um=d['pad'],
                      ADI_db=left[k],Direct_db=d[k],Direct_minus_ADI_db=diff,tail_span_db=tail,
                      stress_db=pressure,within_005=abs(diff)<=.005,
                      F_different_grid_db=angular['F',a][k],ADI_sha=left['monitor_sha'],Direct_sha=d['monitor_sha'],
                      ADI_ref_sha=left['ref_sha'],Direct_ref_sha=d['ref_sha']))
    if final:
        assert {(float(r['dx_um']),r['scope'],r['angle_deg']) for r in checks}=={
            (h,m,a) for h in [.25,.35] for m in ['fund','guided'] for a in [5.153763,10.475314,30.,40.,60.,90.]}
    if checks:cwrite(root/'direct_check.csv',checks)
    return {k:max(v) for k,v in error.items()}
def fdtd(angular,final=False):
    source=FW/'fullwave_through.csv'
    if not source.is_file():return {}
    m=defaultdict(dict);errors=defaultdict(list)
    for r in cread(source):
        assert r['port']=='P2' and float(r['distance_um'])==10
        a=float(r['angle_deg']);h=float(r['grid_um'])
        k=a,h,r['mode'],r['full_y']=='True'
        v=float(r['relative_db'])
        assert abs(v+10*np.log10(float(r['pair_ratio'])/float(r['ref_ratio'])))<1.e-9
        assert r['observable'] not in m[k]
        m[k][r['observable']]=r
    values=[]
    for (a,h,mode,full),r in sorted(m.items(),key=lambda x:(x[0][0],x[0][2],x[0][3],-x[0][1])):
        assert len(r)==4
        primary=r['fund_pair'];v=float(primary['relative_db']);prev=primary['previous_default_fund_db']
        ff=float(angular['F',a]['fund_db'])
        obs={name:float(rec['relative_db']) for name,rec in r.items()}
        tail=float(primary['tail_change_db'])
        coarser=[t for t in m if t[0]==a and t[2:]==(mode,full) and t[1]>h]
        prior=min(coarser,key=lambda t:t[1]) if coarser else None
        diff=v-float(m[prior]['fund_pair']['relative_db']) if prior else None
        direct=abs(v-ff)
        accepted=(mode=='tm' and h<=.12000001 and not full)
        if accepted:errors[a].append(direct+tail)
        values.append(dict(angle_deg=a,grid_um=h,mode=mode,full_y=full,fund_pair_db=v,tm_db=obs['TM_overlap'],
             launch_basis_db=obs['launch_overlap'],flux_db=obs['net_flux'],bpm_fund_db=ff,FW_minus_BPM_db=v-ff,
             change_from_previous_grid_db=diff,previous_grid_um=prior[1] if prior else None,
             adjacent_grid_within_005=abs(diff)<=.005 if diff is not None else None,
             tail_change_db=tail,fine_pressure_control=accepted,historical_fund_db=prev,
             vs_historical_db=v-float(prev) if prev else None,source_sha=primary['pair_sha256'],
             reference_sha=primary['ref_sha256']))
    if final:
        assert {40.,60.,90.}==set(errors)
        assert all((a,h,'tm',False) in m for a in [40.,60.,90.] for h in [.24,.18,.15,.12])
        assert (90.,.24,'tm',True) in m and (90.,.24,'wg',False) in m
    cwrite(FW/'cross_solver.csv',values)
    return {k:max(v) for k,v in errors.items()}
def curved(angular,final=False):
    src=CUR/'event_581.csv'
    if not src.exists():
        if final:raise FileNotFoundError(src)
        return {}
    data=cread(src)
    if (CUR/'supplementary.csv').exists():data+=cread(CUR/'supplementary.csv')
    base=[a for a in data if a['tilt']=='True' and a['launch_ok']=='True']
    out=[];error=defaultdict(list)
    for a in data:
        ang=float(a['angle_deg']);node=round(ang,6)
        assert ('F',node) in angular
        arc=a['curved']=='True';valid=a['tilt']=='True' and a['launch_ok']=='True'
        if valid:assert float(a['input_p0'])>.9995
        for s in ['fund','guided']:
            k=s+'_db';y=float(a[k]);v=float(angular['F',node][k])
            # Only a truly matched, same-source planar comparison is direct.
            line=next((float(b[k]) for b in base if b['curved']=='False' and
                    all(a[t]==b[t] for t in ['source','dx','dz','span'])),None)
            if valid and arc:error[s,node,int(a['route_id'])].append(abs(y-v)+float(a[s+'_last10um_span_db']))
            out.append(dict(event=int(a['event_id']),tag='G4',source=int(a['route_id']),scope=s,
                curve=arc,valid_tilt=valid,span_um=a['span'],dx_um=a['dx'],dz_um=a['dz'],angle_deg=ang,
                input_fund=float(a['input_p0']),through_db=y,proxy_F_db=v,difference_db=y-v if valid else None,
                last_10_um_db=a[s+'_last10um_span_db'],matched_linear_db=line if valid and arc else None,
                curve_minus_linear_db=y-line if valid and arc and line is not None else None,
                active_sha=a['pair_sha256'],control_sha=a['control_sha256']))
    if final:
        assert len(data)==19 and len(base)==18 and len(error)==4
    if out:cwrite(CUR/'directional_check.csv',out)
    return {k:max(v) for k,v in error.items()}
if __name__=='__main__':
    angular={(r['tier'],float(r['angle_deg'])):r for r in cread(BPM/'bpm_native.csv')}
    print('Direct stress dB',direct(angular,'--final' in sys.argv))
    print('fine FDTD stress dB',fdtd(angular,'--final' in sys.argv))
    print('curve stress dB',curved(angular,'--final' in sys.argv))

