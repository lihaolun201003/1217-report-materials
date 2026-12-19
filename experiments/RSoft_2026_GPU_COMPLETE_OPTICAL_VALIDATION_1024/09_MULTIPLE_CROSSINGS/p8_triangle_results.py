"""Verify 559/744/980 raw geometries and four-state propagation outputs."""
from p8_common import *
for env in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[env]='1'
import numpy as np
CHECKS=ROOT/'triangle_readback'
PASS='PARTIALLY_VALIDATED';FAIL='UNCONVERGED';WEAK='UNRESOLVED'
TRI=(559,744,980)
ARM=('blank','A','B','AB')
SCOPES=('fund','guided','window')
def profiles(rec):
    rows0=[];compare=[];by={}
    for k,v in [('tri_index_read','ARC_FREE'),('tri_index_final','annular_chords')]:
        q=rec.load(k,'analysis.json')
        if q is None:continue
        d=JOBS/k;p=d/'gates.csv'
        t=rec.done['p8_'+k]
        assert sha(p)==t['outputs'][p.name]
        assert sha(d/'profiles.csv.gz')==t['outputs']['profiles.csv.gz']
        same=cread(p)
        assert len(same)==q['checked']
        for s in same:
            j=s['id'];old=rec.done[j];location=ROOT.parent/old['cwd']
            assert s['ipf_sha']==old['outputs']['out.ipf']==sha(location/'out.ipf')
            assert s['design_sha']==old['inputs']['design.ind']
            passed=asbool(s['geometry_pass'])
            status=PASS if passed else FAIL
            by[v,int(s['route']),int(s['section'])]=s
            rows0.append(dict(model=v,status=status,**s))
            rec.quality_group(j[3:],status,'triangle_material_profiles.csv',
              'XY 材料截面经原始圆弧复核。仅作为端口几何证据。'if passed else'近垂交叉的法向误差过大。改用同心圆边界分段。')
        rec.quality_group(k,PASS if q['all_pass']else FAIL,'triangle_material_profiles.csv',
             f"三角交叉群折射率剖面通过 {q['passed']}/{q['checked']}。",False)
    for n in TRI:
        for j in range(7):
            a=by.get(('ARC_FREE',n,j));b=by.get(('annular_chords',n,j))
            if not a:continue
            old=float(a['absolute_integrated_error_um2']);target=a if n==744 else b
            new=float(target['absolute_integrated_error_um2'])if target else None
            compare.append(dict(route=n,section=j,z_um=float(a['z_um']),original=a['id'],retained=target['id']if target else None,
               previous_error_um2=old,retained_error_um2=new,improvement_factor=old/new if new else None,
               previous_max_edge_um=a['peak_normal_edge_distance_um'],retained_max_edge_um=(target or{}).get('peak_normal_edge_distance_um'),
               previous_pass=asbool(a['geometry_pass']),retained_pass=asbool(target['geometry_pass'])if target else None,
               proxy='nominal_circle_unmodified'if n==744 else'piecewise_linear_exact_annular_edges'))
    if rows0:table('triangle_material_profiles.csv',rows0)
    if compare:table('triangle_material_comparison.csv',compare)
    return rows0,compare
def verify_fields(r,q,d,t):
    # Each cut is independently integrated from its complex array, without
    # reusing the stored modal amplitudes, including every member and reference.
    stamp=dict(job=sha(d/'task.json'),raw=t['outputs']['planes.npz'],trace=t['outputs']['trace.csv.gz'],
          script=sha(Path(__file__)))
    target=CHECKS/(r['id']+'.json')
    if target.is_file()and'--verify'not in sys.argv:
        v=jread(target)
        if v['input']==stamp:return v['records']
    assert sha(d/'trace.csv.gz')==stamp['trace']and sha(d/'planes.npz')==stamp['raw']
    table0=cread(d/'trace.csv.gz')
    assert len(table0)==q['steps']+1
    with np.load(d/'planes.npz',allow_pickle=False)as fields:
        names=list(fields['arm_names']);assert names==list(ARM)
        modes=fields['modes_half'].reshape(2,-1)
        assert np.max(abs(modes@modes.T-np.eye(2)))<1.e-9
        a=fields['fields_positive'];z=fields['z'];s=fields['s'];ix=fields['cut_indices']
        assert a.shape==(4,4,q['ny'],q['nx'])and np.isfinite(a).all()
    records=[]
    for j,point in enumerate(ix):
        ref=table0[int(point)]
        assert abs(float(ref['z_um'])-z[j])<1.e-8 and abs(float(ref['arc_from_first_um'])-s[j])<1.e-8
        for i,n in enumerate(names):
            v=a[j,i].ravel()
            c=np.array([np.vdot(u,v)for u in modes])
            window=float(np.vdot(v,v).real);fund=float(abs(c[0])**2);higher=float(abs(c[1])**2)
            residue=v-c@modes;defect=window-fund-higher-float(np.vdot(residue,residue).real)
            refvals=np.array([float(ref[n+'_'+k])for k in ('fund','odd_x','window','fund_re','fund_im','odd_re','odd_im')])
            calc=np.array([fund,higher,window,c[0].real,c[0].imag,c[1].real,c[1].imag])
            err=float(np.max(abs(refvals-calc)))
            assert err<5.e-10 and abs(defect)<5.e-10
            records.append(dict(id=r['id'],route=q['route'],tier=q['tier'],stage=('first','midpoint','second','exit')[j],branch=n,
                  index=int(point),arc_from_first_um=float(s[j]),lab_z_um=float(z[j]),fund=fund,higher=higher,guided=fund+higher,
                  window=window,nonmodal=window-fund-higher,phase_rad=float(np.angle(c[1]*c[0].conj()))if higher>1.e-14 else None,
                  reconstructed_observable_error=err,modal_closure_defect=defect,sha256=stamp['raw']))
    save(target,dict(input=stamp,records=records));return records
def metrics(n,events,tier,method,raw,job,d):
    rows0=[]
    for k in SCOPES:
        a,b,j=[raw[f'{a}_{k}_db']for a in ('A','B','AB')]
        delta=raw[k+'_interaction_db']
        assert abs(j-a-b-delta)<1.e-8
        ws=[raw[a+'_'+k+'_span_db']for a in ('A','B','AB')]
        w=raw[k+'_interaction_span_db']
        ok=raw.get('launch_ok',True)
        if method=='BeamPROP'and k!='window':
            mode='p0'if k=='fund'else'guided'
            error=abs(raw['projection_'+mode+'_interaction_db']-delta)
            tilt=raw['projection_'+mode+'_bracket_span_db']
        else:error=tilt=None
        limit=max([w,*ws]+[v for v in (error,tilt)if v is not None])
        label=WEAK if not ok else FAIL if limit>.005 else PASS
        rows0.append(dict(id=job,route=n,events=events,tier=tier,method=method,scope=k,power_a_db=a,power_b_db=b,
           independent_sum_db=a+b,joint_db=j,interaction_db=delta,max_last10um_change_db=max(ws),
           interaction_span_db=w,projected_interaction_error_db=error,reference_index_drift_db=tilt,
           launch=ok,local_status=label,component_spans_db=ws,trace=rooted(d/'trace.csv.gz'),absolute_xt_db=None))
    return rows0
def propagation(rec):
    dataset=[];fields=[]
    for r in rows(ROOT/'triangle_690_fft_inputs.csv'):
        k=r['id'][3:];q=rec.load(k,'analysis.json')
        if not q:continue
        t=rec.done[r['id']];d=JOBS/k
        assert q['input_sha']==r['input_sha']==t['inputs']['input.json']
        assert q['max_modal_excess']<1.e-9 and q['max_gain']<1.e-9 and q['parity_error']<1.e-10
        fields.extend(verify_fields(r,q,d,t))
        group=metrics(q['route'],q['events'],q['tier'],'Frenet_FFT',q,r['id'],d);dataset.extend(group)
        verdict=group[0]['local_status']
        rec.quality_group(k,verdict,'triangle_interactions.csv','正向标量四组，16 片复场重积分。判读主线基模，另列导模和窗口功率。')
    for n in TRI:
        for tag in ('m','f','w','t','l'):
            k=f'tri_post_{n}_{tag}';q=rec.load(k,'contrast.json')
            if not q:continue
            assert len(q['jobs'])==4
            d=JOBS/k;t=rec.done['p8_'+k]
            assert sha(d/'trace.csv.gz')==t['outputs']['trace.csv.gz']
            for raw in q['jobs']:
                h=rec.done['p8_'+raw]
                for g in ('out.fld','out.mon'):assert sha(JOBS/raw/g)==h['outputs'][g]
            group=metrics(n,q['events'],tag,'BeamPROP',q['summary'],'p8_'+k,d);dataset.extend(group)
            rec.quality_group(k,group[0]['local_status'],'triangle_interactions.csv',
                   '单向 BeamPROP 真实圆弧四组，通过端复场与末段独立复核。不能支持反射或绝对串扰。')
    if dataset:table('triangle_interactions.csv',dataset)
    if fields:table('triangle_field_replay.csv',fields)
    return dataset,fields
def summary(dataset):
    out=[];cross=[]
    for n in TRI:
        for scope in SCOPES:
            groups={}
            for method,desired,controls in [('Frenet_FFT',['M','F','T','W','U'],[('F','M'),('T','M'),('W','M'),('U','F')]),
                           ('BeamPROP',['m','t','f','w','l'],[('f','t'),('t','m'),('w','m'),('l','m')])]:
                rows0={q['tier']:q for q in dataset if q['scope']==scope and q['method']==method and q['route']==n}
                groups[method]=rows0
                if not rows0:continue
                pending=[k for k in desired if k not in rows0]
                for field in ['interaction_db','joint_db','independent_sum_db']:
                    ds={a+'_minus_'+b:rows0[a][field]-rows0[b][field]if a in rows0 and b in rows0 else None for a,b in controls}
                    values=[r[field]for r in rows0.values()];x=max((abs(t)for t in ds.values()if t is not None),default=None)
                    passed=all(q['local_status']==PASS for q in rows0.values())
                    verdict=FAIL if not passed or (x is not None and x>.005)else WEAK if pending else PASS
                    desc=('above'if min(values)>.005 else'below'if max(values)<-.005 else'inside'if max(abs(t)for t in values)<=.005 else'mixed')
                    out.append(dict(route=n,scope=scope,method=method,observable=field,completed=sorted(rows0),pending=pending,
                        observed_min_db=min(values),observed_max_db=max(values),largest_checked_delta_db=x,
                        limit_db=.005,location_against_band=desc if field=='interaction_db'else None,status=verdict,**ds))
            for x,y in [('M','m'),('U','f')]:
                u=groups['Frenet_FFT'].get(x);v=groups['BeamPROP'].get(y)
                if u and v:
                    row=dict(route=n,scope=scope,FFT=x,BeamPROP=y,active=u['events'],
                            boundary_equivalent=False,transverse_step_equal=x=='U',
                            step_note='Same central geometry and end stations, distinct basis, boundary and longitudinal stepping.')
                    for f in ['interaction_db','joint_db','independent_sum_db']:row['FFT_minus_BPM_'+f]=u[f]-v[f]
                    cross.append(row)
    if out:table('triangle_convergence.csv',out)
    if cross:table('triangle_method_deltas.csv',cross)
    return out,cross
def read(rec):
    gates,contrast=profiles(rec)
    d,f=propagation(rec)
    conv,cross=summary(d)
    info=dict(index_profiles=len(gates),index_accepted=sum(v['status']==PASS for v in gates),
         final_round_accepted=sum(bool(r['retained_pass'])for r in contrast),frozen_material_sites=21,
         groups=Counter(v['method']for v in d if v['scope']=='fund'),field_replays=len(f),
         largest_field_replay_error=max((r['reconstructed_observable_error']for r in f),default=None),
         largest_field_closure_error=max((abs(r['modal_closure_defect'])for r in f),default=None),
         mesh_gates=Counter(r['status']for r in conv if r['observable']=='interaction_db'),
         comparisons=len(cross),limits='Forward through power only. No absolute crosstalk, backward power or receiver estimate.')
    save('TRIANGLE_SUMMARY.json',info);return info
if __name__=='__main__':
    from p8_tables import Records
    print(read(Records()))

