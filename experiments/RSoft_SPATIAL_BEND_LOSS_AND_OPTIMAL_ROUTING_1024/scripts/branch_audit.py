"""Separate terminal contrast from a stress test of earlier contamination.

No active minus blank power subtraction is legitimate for these coherent
fields. Report both amplitudes as powers. Any burst of the blank after the
split and changes induced by the outgoing boundary are diagnostic only.
"""
from common import *
from collections import defaultdict
D=ROOT/'10_crosstalk_validation/modal'
BOARDS={'Z2177':'bent_neighbour','Z1778':'port_1778'}
OUT=D/'branch_boundary'
def db(v):
    if np.isscalar(v):return 10*math.log10(v) if v>0 else None
    return 10*np.log10(np.where(v>0,v,np.nan))
def monitor(path,key):
    m=jread(path/'execution.json')
    assert m['success'] and m['outputs']['out.mon']==key==sha(path/'out.mon')
    a=np.loadtxt(path/'out.mon',skiprows=5)
    assert np.isfinite(a).all() and a.shape[1]==11 and np.all(np.diff(a[:,0])>0.)
    return a
def temporal(s,a,b):
    x=(s>.8)&(s<=5.6)
    p=np.flatnonzero(x)[np.argmax(b[x])]
    k=np.flatnonzero(x)[np.argmax(a[x])]
    end=np.searchsorted(s,5.75)
    y=(s>5.5)&(s<=5.75)
    bp=b[p];ap=a[k]
    high=max(float(np.ptp(a[y])),float(np.max(b[y])))
    return dict(blank_peak_mm=s[p],on_peak_mm=s[k],blank_peak_db=db(bp),on_peak_db=db(ap),
        on_at_blank_peak_db=db(a[p]),blank_at_on_peak_db=db(b[k]),peak_difference_db=db(ap/bp),
        local_peak_contrast=bool(ap>10*bp),sample_575_active_db=db(a[end]),sample_575_blank_db=db(b[end]),
        sample_575_tail_floor_db=db(high),sample_575_margin_db=db(a[end]/high) if high else None,
        late_peak_ratio_db=db(b[p]/a[end]),absolute_transfer_claim=False)
def transfer_lookup(tag,desc):
    ev=cread(D/'incident'/(tag+'_h28w_events.csv'))
    v,=[q for q in ev if int(q['source'])==desc['source'] and int(q['victim'])==desc['victim']]
    assert abs(float(v['shared_mm'])-desc['overlap_um']*.001)<1e-6
    return v
def full(tag,final=False):
    base=D/BOARDS[tag]
    if not (base/'continuous_checks.csv').exists():
        assert not final
        return []
    pairs=cread(base/'continuous_checks.csv')
    out=[]
    for r in pairs:
        if r['location']!='output':continue
        tier=r['tier']
        a,b=[monitor(S/r[k+'_path'],r[k+'_monitor_sha']) for k in ['on','off']]
        assert np.array_equal(a[:,0],b[:,0])
        d=jread(base/tier/'projection.json')
        pred=transfer_lookup(tag,d)
        z=(a[:,0]-d['peel_um'])*.001
        active=a[:,8:11].sum(1)/a[0,1];blank=b[:,8:11].sum(1)/b[0,1]
        p=np.searchsorted(z,0.)
        q=temporal(z,active,blank)
        end=active[-1]
        assert abs(end-float(r['active_power']))<1.e-20+1e-9*end and r['full_pair_valid']=='False'
        # Frame offset changes arc-length coordinate, never the receiver's physical length.
        true_length=(d['prefix_um']+d['overlap_um']+d['receiver_s_um'])*.001
        assert abs(true_length-float(pred['path_length_mm']))<1.e-6
        alpha=true_length*.005
        q.update(source=d['source'],victim=d['victim'],board=tag,tier=tier,dx=float(r['h']),dz=float(r['dz']),pad=float(r['pad']),
           overlap_mm=d['overlap_um']*.001,physical_length_mm=true_length,
           common_db=db(active[p]),common_off_db=db(blank[p]),end_db=db(end),end_off_db=db(blank[-1]),
           terminal_margin_db=float(r['margin_db']) if r['margin_db'] else None,terminal_local_pass=r['local_contrast_pass']=='True',
           transfer_minus_local_db=db(end/active[p]),end_shape_check_db=float(r['on_reprojection_error_db']),
           terminal_3db_scaled=db(end)-alpha,local_h28_db=float(pred['local_3_db']),out_h28_before_alpha_db=float(pred['outgoing_db_before_alpha']),
           local_minus_h28_db=db(active[p])-float(pred['local_3_db']),out_minus_h28_db=db(end)-float(pred['outgoing_db_before_alpha']),
           on_sha=r['on_monitor_sha'],off_sha=r['off_monitor_sha'])
        out.append(q)
    if final:assert len(out)==4 and {q['tier'] for q in out}==set('CMWF')
    return out
def branches(final=False):
    tests=defaultdict(dict)
    for p in sorted(OUT.glob('Z*/exit_*.json')):
        r=jread(p)
        if r['length_um']<=50:continue
        assert sha(S/r['incident_path'])==r['incident_sha']
        assert abs(r['initial_z']-r['start_um'])<.05
        key=(r['board'],r['tier'],r['bc'],r['pad'],r['length_um'])
        tests[key][r['receiver']]=r
    results=[]
    for key,part in tests.items():
        if set(part)!={False,True}:
            assert not final,key
            continue
        x,y=[part[v] for v in [True,False]]
        a,b=[monitor(S/t['path'],t['log_sha']) for t in [x,y]]
        assert np.array_equal(a[:,0],b[:,0])
        z=(a[:,0]-x['peel_um'])*.001
        active=a[:,8:11].sum(1)*x['scale_to_parent']
        blank=b[:,8:11].sum(1)*y['scale_to_parent']
        q=temporal(z,active,blank)
        q.update(board=key[0],tier=key[1],bc=key[2],pad=key[3],length_um=key[4],
          on_key=x['key'],off_key=y['key'],on_sha=x['log_sha'],off_sha=y['log_sha'],on_end_db=x['end_db'],
          off_end_db=y['end_db'],source_restart_max_db=max(abs(t['restart_source_db']) for t in (x,y)),
          receiver_restart_max_db=max(abs(t['restart_receiver_db']) for t in (x,y)),
          end_projection_difference_db=x['end_db']-x['end_fld_db'])
        results.append(q)
    if final:assert len(results)>=6
    return results
def rollup(final=False):
    OUT.mkdir(exist_ok=True,parents=True)
    records=sum([full(t,final) for t in BOARDS],[])
    branches0=branches(final)
    for p,table in [('terminal',records),('boundary',branches0)]:
        if not table:continue
        cwrite(OUT/(p+'.csv'),table)
        for q in table:
            print(q['board'],q['tier'],q.get('bc','full'),round(q['blank_peak_db'],3),round(q['sample_575_active_db'],3),round(q['sample_575_margin_db'],3),q['local_peak_contrast'])
    # Same immediate incident profile for each pair of selectors, including phase.
    lock={}
    for q in branches0:
        key=(q['board'],q['tier'])
        for k in ['on_key','off_key']:
            pt=OUT/q['board']/(q[k]+'.json')
            h=jread(pt)['incident_sha']
            assert lock.setdefault((*key,k),h)==h
    return records,branches0
if __name__=='__main__':rollup('--final' in sys.argv)

