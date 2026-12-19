"""Calibrated pair reduction. Neighbor leakage and the through path remain separate observables."""
from p8_cluster import *
def clean(x):
    if isinstance(x,(float,np.floating)):return float(x) if math.isfinite(x) else None
    if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
    if isinstance(x,(tuple,list)):return [clean(v) for v in x]
    if isinstance(x,np.bool_):return bool(x)
    return x
def paired(prefix):
    names=[prefix+str(i) for i in (0,1)]
    cases=[readnew(k) for k in names]
    ref,s0,t0=cases[0];sig,s1,t1=cases[1]
    assert not s0['pair'] and s1['pair']
    assert all(v==s1[k] for k,v in s0.items() if k not in ('inputs','command_digest','pair'))
    assert abs(sig[-1][0]-s0['z_length_um'])<=s0['dz']+.01
    assert len(sig[0])==(5 if s0['split'] else 8)
    m=contrast(sig,ref)
    trace=[]
    for a,b in zip(sig,ref):
        v=case_values(a);w=case_values(b)
        r=dict(z_um=a[0],**v,**{'reference_'+k:t for k,t in w.items()})
        for sc in ('fund','guided','window'):
            if sc=='fund' and s0['mode']!=0:continue
            val=-db(v[sc],w[sc])
            r[sc+'_db']=val if math.isfinite(val) else None
        trace.append(r)
    table(Path.cwd()/'trace.csv.gz',trace)
    projections={}
    for i,(loc,r) in enumerate(zip(names,[ref,sig])):
        p=r[-1];k='pair' if i else 'reference'
        projections[k]=projected(JOBS/loc,s0['axes'][0],p,s0['dz']+.02)
        if not s0['split']:
            projections[k+'_neighbor']=projected(JOBS/loc,s0['axes'][1],[p[0],p[5],p[2],p[6],p[7]],s0['dz']+.02)
    m['source_mode']=s0['mode']
    if s0['mode']!=0:
        m['raw_fund_ratio_diagnostic']=m.pop('fund_db')
        m['fund_db']=None
        m['fund_port_stable']=None
        m['fund_span_db']=None
        m['fund_min_db']=None
        m['fund_max_db']=None
    ps=projections['pair'][1];pr=projections['reference'][1]
    m['mode_launch_fraction']=sig[0][[1,3,4][s0['mode']]]/sig[0][2]
    m['launch_ok']=m['launch_ok'] and m['mode_launch_fraction']>.997
    m['guided_qr_disagreement_db']=abs(ps['guided_monitor_disagreement_db'])
    m['fund_qr_disagreement_db']=abs(ps['fundamental_monitor_disagreement_db']) if s0['mode']==0 else None
    m['guided_qr_db']=-db(ps['guided'],pr['guided'])
    m['fund_qr_db']=-db(ps['p0'],pr['p0']) if s0['mode']==0 else None
    m['primary_max_excess_power']=max(q[1]+q[3]+q[4]-q[2] for q in sig)
    m['primary_ref_max_excess_power']=max(q[1]+q[3]+q[4]-q[2] for q in ref)
    m['end_undershoot_um']=s0['z_length_um']-sig[-1][0]
    m['secondary_known']=not s0['split']
    if not s0['split']:
        nn=projections['pair_neighbor'][1];nr=projections['reference_neighbor'][1]
        m['neighbor_qr_guided_db']=db(nn['guided'],sig[0][2])
        m['neighbor_qr_fund_db']=db(nn['p0'],sig[0][2])
        m['neighbor_qr_floor_guided_db']=db(nr['guided'],ref[0][2])
        m['neighbor_qr_floor_fund_db']=db(nr['p0'],ref[0][2])
        m['end_unprojected_power']=sig[-1][2]-m['guided']-m['neighbor_guided']
        m['end_ref_unprojected_power']=ref[-1][2]-m['ref_guided']-m['ref_neighbor_guided']
        # Two port subspaces need not be orthogonal. Do not convert this residual into inferred radiated power.
        m['min_unprojected_power_last10']=min(r['window']-r['guided']-r['neighbor_guided'] for r in trace if r['z_um']>=sig[-1][0]-10.)
        for key in ('fund','guided'):
            u=[db(r['neighbor_'+key],sig[0][2]) for r in trace if r['z_um']>=sig[-1][0]-10.]
            m['neighbor_'+key+'_span_db']=max(u)-min(u) if all(math.isfinite(x) for x in u) else None
    else:m['end_unprojected_power']=sig[-1][2]-m['guided']
    save(Path.cwd()/'paired.json',clean(dict(prefix=prefix,jobs=names,description=s0,values=m,projections=projections,
         processing_sha256=sha(__file__),field_parser_sha256=sha(ROOT/'p8_cluster.py'))))
    print(prefix,'IL(fund,guided)',m['fund_db'],m['guided_db'],'neighbor guided raw dB',m.get('neighbor_guided_raw_db'),'launch',m['launch_ok'])
if __name__=='__main__':paired(sys.argv[1])

