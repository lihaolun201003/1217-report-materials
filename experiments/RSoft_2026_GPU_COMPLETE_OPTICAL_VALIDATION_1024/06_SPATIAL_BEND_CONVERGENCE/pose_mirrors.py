"""Check signed-height mirrors and retain both unweighted and design-family summaries."""
from aggregate import *
import statistics
def identity(q):
    return (val(q,'angle_deg'),abs(val(q,'height_um')),val(q,'R_mm'),val(q,'F_run_mm'),val(q,'F_ratio'))
def mirror_fields(a,b):
    import numpy as np
    from verify_migration import readmon,pb
    lhs=load(R/a);rhs=load(R/b)
    paths=[R/v['path'] for v in (lhs,rhs)]
    h=[v['monitor_sha256'] for v in (lhs,rhs)]
    f=P/'analysis_cache'/('mirror_'+lhs['id']+'_'+rhs['id']+'.json')
    if f.exists() and load(f)['monitor_hashes']==h:return load(f)
    raw=[];waves=[]
    for v,d in zip((lhs,rhs),paths):
        assert sha(d/'out.mon')==v['monitor_sha256']
        assert sha(d/'out.fld')==v['field_sha256']
        raw.append(readmon(d/'out.mon'))
        waves.append(pb.read_field(d/'out.fld'))
    assert np.array_equal(raw[0][:,0],raw[1][:,0])
    u,v=waves
    assert np.array_equal(u[0],v[0]) and np.allclose(u[1],-v[1][::-1]) and abs(u[3]-v[3])<1e-9
    x=u[2];y=v[2][::-1,:]
    overlap=abs(np.vdot(x,y))**2/(np.vdot(x,x).real*np.vdot(y,y).real)
    assert np.isfinite(overlap) and -.000001<=overlap<=1.000001
    result=dict(monitor_hashes=h,reflected_power_overlap=float(overlap),full_profile_max_power_gap=float(np.max(abs(raw[0][:,1:5]-raw[1][:,1:5]))),
       phase_unaligned_relative_field_gap=float(np.linalg.norm(x-y)/np.linalg.norm(x)),n_planes=len(raw[0]))
    save(f,result)
    return result
def update():
    recorded=read(B/'equal_pose_coverage.csv');results=readq(B/'native_equal_pose.csv')
    groups=defaultdict(list)
    for q in recorded:groups[q['grid'],identity(q)].append(q)
    assert sum(t=='M' for t,k in groups)==81
    assert sum(len(a)==2 and k[0]=='M' for k,a in groups.items())==12
    db=load(SW/'initial.json')|load(SW/'adaptive.json')
    lookup={(q['grid'],q['scope'],q['pair']):q for q in results}
    checks=[]
    for (t,k),series in sorted(groups.items()):
        if len(series)!=2:continue
        minus,plus=sorted(series,key=lambda q:val(q,'height_um'))
        assert val(minus,'height_um')==-val(plus,'height_um')
        for arm in 'EF':
            def seq(q):return db['s'+q['pair']+arm]['sequence']
            assert [[L,x,-y] for L,x,y in seq(minus)]==seq(plus)
            me,pe=[q.get(arm+'_evidence') for q in (minus,plus)]
            q=dict(grid=t,angle_deg=k[0],abs_h_um=k[1],radius_mm=k[2],arm=arm,
                positive=plus['pair'],negative=minus['pair'],observed=bool(me and pe),positive_evidence=pe,negative_evidence=me)
            if me and pe:
                q.update(mirror_fields(me,pe))
                for sc in SC:
                    q[sc+'_db_pos_minus_neg']=val(load(R/pe),sc+'_db')-val(load(R/me),sc+'_db')
                    x,y=lookup.get((t,sc,plus['pair'])),lookup.get((t,sc,minus['pair']))
                    if x and y:q[sc+'_contrast_pos_minus_neg']=val(x,'F_minus_E_db')-val(y,'F_minus_E_db')
            checks.append(q)
    table(B/'signed_EF_mirrors.csv',checks)
    sets=[]
    for t in 'MFU':
        for sc in SC:
            for view in ['all','dual_local']:
                valid=lambda a:view=='all' or (flag(a['E_local_ok']) and flag(a['F_local_ok']))
                candidates={identity(a) for a in recorded if a['grid']==t and valid(a)}
                current=[q for q in results if q['scope']==sc and q['grid']==t and valid(q)]
                box=defaultdict(list)
                for u in current:box[identity(u)].append(u)
                x=[statistics.fmean(val(q,'F_minus_E_db') for q in a) for a in box.values()]
                def win(q,direction):return direction*val(q,'F_minus_E_db')>EPS+val(q,'readout_variation_sum_db') and q['status']=='PARTIALLY_VALIDATED'
                sets.append(dict(grid=t,scope=sc,subset=view,n_signed_measured=len(current),n_groups_measured=len(box),
                    n_groups_planned=len(candidates),groups_complete_within_grid=sum(len(a)==len(groups[t,k]) for k,a in box.items()),
                    mean_group_contrast_db=statistics.fmean(x) if x else None,median_group_contrast_db=statistics.median(x) if x else None,
                    E_lower_by005_plus_meter_all_signed=sum(all(win(v,1) for v in a) and len(a)==len(groups[t,k]) for k,a in box.items()),
                    F_lower_by005_plus_meter_all_signed=sum(all(win(v,-1) for v in a) and len(a)==len(groups[t,k]) for k,a in box.items()),
                    measured_readout_flags=sum(q['status']!='PARTIALLY_VALIDATED' for q in current)))
    table(B/'EF_geometry_groups.csv',sets)
if __name__=='__main__':update()
