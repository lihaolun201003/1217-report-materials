"""Verify the 16 historical coherent stress conditions and close the missing batches.
No new optical computation here. A case is admitted to board statistics only if all
9,372 unique responses are verified at both spectral resolutions.
"""
from wave_prepare import *
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
import numpy as np
O=S/'11_loss_aware_milp';W=S/'12_robustness/continuous';N=S/'06_physical_mechanism/coherent'
PRIORITY=('O0','O1','O2','O3','O6','R4')
CLASSES=('h24w','h28w')
SCOPES=('fund','guided')
SCENARIOS={'nominal':'Reference waveguide at 1.31 um, width and height 7 um, n_core 1.5065',
  'width_minus':'Square side 6.75 um','width_plus':'Square side 7.25 um','contrast_minus':'n_core 1.506175','contrast_plus':'n_core 1.506825',
  'lambda_minus':'Wavelength 1.29 um','lambda_plus':'Wavelength 1.33 um',
  'scale_minus':'Uniform path lengths and radii times 0.999','scale_plus':'Uniform path lengths and radii times 1.001'}
def persisted(job):
    path=D/'wave_jobs'/job
    if not (path/'task.json').is_file():return
    receipt=jread(path/'task.json')
    if receipt['state']!='COMPLETED':return
    assert receipt['id']==job and int(receipt['rc'])==0
    data=path/'result.json'
    assert receipt['outputs']['result.json']==sha(data)
    x=jread(data)
    assert x['job']==job and x['input_sha256']==sha(path/'input.json')
    assert x['source_sha256']==sha(D/'wave_worker.py')
    assert x['guide']['gap_to_fourth']>0 and x['straight230']['ref_fund']>.997
    assert max(abs(x['straight230'][k]) for k in ('fund_db','guided_db','window_db'))<1e-6
    return x,data,receipt['outputs']['result.json']
def controls():
    out=[];science=[]
    for path in sorted((D/'wave_jobs').glob('audit_wave_test_*')):
        data=persisted(path.name)
        if not data:continue
        x,f,h=data
        assert x['control'] and len(x['d4'])==7
        a=max(v['action_L2'] for v in x['d4']);b=max(v['composition_L2'] for v in x['d4'])
        assert max(a,b)<1e-7
        diff=max((max(v['diff'].values()) for v in x['witness']),default=None)
        if diff is not None:assert diff<1e-7
        out.append(dict(job=path.name,digest=h,case=x['protocol']['case'],level=x['protocol']['level'],D4_tests=len(x['d4']),
           action_max=a,composition_max=b,straight230_fund_db=x['straight230']['fund_db'],reference_fund=x['straight230']['ref_fund'],
           gap_to_fourth=x['guide']['gap_to_fourth'],archived_samples=len(x['witness']),largest_old_difference=diff))
        science.append(dict(id=path.name,status='PARTIALLY_VALIDATED',evidence='00_HISTORICAL_AUDIT/wave_controls.csv',
            reason='独立连续传播模型通过 230 mm 直线、对称性和适用的历史见证点复核，控制不代表整版精度。'))
    cwrite('wave_controls.csv',out)
    return out,science
def select(lib):
    h={v['route_hash']:i for i,v in enumerate(lib)};assert len(h)==len(lib)
    picked=defaultdict(list);maps=[]
    for f in (O/'selection_map.csv.gz',O/'robust32/R4/geometry.csv'):
        for r in rows(f):
            t=r.get('board') or 'R4';i=h[r['route_hash']]
            assert int(lib[i]['id'])==int(r['route_id']) and int(lib[i]['variant'])==int(r['variant'])
            if r.get('index'):assert int(r['index'])==i
            picked[t].append((int(r['route_id']),i))
    for r in jread(RAW/'spectral/geometry/Z1778.json')['entries']:picked['Z1778'].append((int(r['id']),h[r['route_hash']]))
    index={}
    for board,records in picked.items():
        ordered=sorted(records)
        assert [r[0] for r in ordered]==list(range(1,1025))
        index[board]=np.asarray([r[1] for r in ordered],dtype=int)
        if board in PRIORITY or board=='Z1778':
            for rid,i in ordered:
                v=lib[i];maps.append(dict(board=board,route_id=rid,index=i,route_hash=v['route_hash'],seq_key=v['seq_key']))
    assert np.array_equal(index['O0'],index['Z1778'])
    cwrite('wave_selected_routes.csv.gz',maps)
    return index
def nominal(lib,level):
    fn=N/(level+'_LIB.csv.gz');data=np.empty((2,len(lib)))
    for i,r in enumerate(rows(fn)):
        e=lib[i]
        assert (r['route_hash'],r['seq_key'],int(r['index']))==(e['route_hash'],e['seq_key'],i)
        for j,k in enumerate(SCOPES):data[j,i]=float(r[k+'_db'])+.005*float(r['length_mm'])
    assert i==len(lib)-1 and np.isfinite(data).all() and data.min()>0
    return data
def readback(spec,lib,by,science):
    frozen=cread(D/'wave_legacy_batches.csv')
    assert len(frozen)==2352
    examined=[];all_cases={'nominal':{k:nominal(lib,k) for k in CLASSES}}
    old={(r['level'],r['case']):r for r in rows(W/'results.csv')}
    steps=Counter()
    for level,case in spec['jobs']:
        tag=level+'_'+case;plan=old_plan(level,case,spec);protocol=uid(plan)
        data={};rec=[]
        for g in (r for r in frozen if r['tag']==tag):
            assert g['protocol']==protocol
            i=int(g['batch']);keys=spec['seq_keys'][i*64:(i+1)*64];assert len(keys)==int(g['n'])
            if g['state']=='ARCHIVED_RAW_REPLAY_OK':
                path=Path(g['input_path']);hashv=sha(path)
                assert hashv==g['sha256'];x=jread(path);source='legacy_raw'
            else:
                job=g['new_job'];v=persisted(job)
                if not v:
                    rec.append(dict(tag=tag,batch=i,source='pending',n=len(keys),job=job));continue
                x,path,hashv=v;source='new_independent';assert not x['control']
                science.append(dict(id=job,status='PARTIALLY_VALIDATED',evidence='00_HISTORICAL_AUDIT/wave_reconciled_batches.csv',
                     reason='逐条长度、参考功率、模态和无增益检查通过。双分辨率差异与对应整板影响单独列示。'))
            assert x['identity']==protocol and len(x['rows'])==len(keys)
            for r,k in zip(x['rows'],keys):
                qualify(r,k,by[k],plan['factor']);assert k not in data
                data[k]=[r[t+'_db']+r['length_um']*.000005 for t in SCOPES]
            rec.append(dict(tag=tag,batch=i,source=source,n=len(keys),job=g.get('new_job'),result_path=str(path),sha256=hashv,identity=protocol))
        assert len(rec)==147
        examined+=rec
        for r in rec:steps[r['source']]+=int(r['n'])
        if len(data)!=len(by):continue
        y=np.array([data[v['seq_key']] for v in lib],float).T
        assert y.shape==(2,9427) and np.isfinite(y).all() and np.min(y)>0
        if (level,case) in old:
            a=old[level,case];assert a['plan']==protocol
            p=W/(tag+'.csv.gz');assert sha(p)==a['sha256']
            for i,r in enumerate(rows(p)):
                assert r['route_hash']==lib[i]['route_hash'] and r['seq_key']==lib[i]['seq_key']
                for j,k in enumerate(SCOPES):assert abs(float(r[k+'_total_db'])-y[j,i])<1e-10
            assert i==9426
        else:
            fn='wave_completed/'+tag+'.csv.gz'
            def exp():
                for i,v in enumerate(lib):
                    yield dict(index=i,route_id=v['id'],route_hash=v['route_hash'],seq_key=v['seq_key'],length_mm=v['length_mm']*plan['factor'],
                               fund_total_db=y[0,i],guided_total_db=y[1,i],model='coherent_fabrication_1',level=level,case=case)
            if not (D/fn).exists():cwrite(fn,exp())
            for i,r in enumerate(rows(D/fn)):
                assert r['seq_key']==lib[i]['seq_key'] and abs(float(r['fund_total_db'])-y[0,i])<1e-12 and abs(float(r['guided_total_db'])-y[1,i])<1e-12
            assert i==9426
        all_cases.setdefault(case,{})[level]=y
    assert sum(steps.values())==149952 and steps['legacy_raw']==139912
    cwrite('wave_reconciled_batches.csv',examined)
    return all_cases,steps
def reduce_boards(all_cases,index,lib):
    before=all_cases['nominal'];scores=[];checks=[];tails=[];selected=[];wide=[];reg=[]
    old_summary={(r['board'],r['scope'],r['scenario']):r for r in rows(W/'scenario_summary.csv')}
    old_check={(r['board'],r['scope'],r['scenario']):r for r in rows(W/'resolution.csv')}
    aligned=[]
    for case,pair in all_cases.items():
        if set(pair)!=set(CLASSES):continue
        aligned.append(case)
        for board,ix in {**index,'all_entries':np.arange(9427)}.items():
            for j,scope in enumerate(SCOPES):
                current=pair['h28w'][j,ix];coarse=pair['h24w'][j,ix]
                nominal=before['h28w'][j,ix];diff=current-nominal
                err=current-coarse;err_response=diff-(coarse-before['h24w'][j,ix])
                u=int(np.argmax(current));r=int(np.argmax(abs(diff)))
                sel=(board,scope,case)
                statistics=dict(board=board,scope=scope,scenario=case,n=len(ix))
                check=dict(**statistics,h28_minus_h24_mean_db=err.mean(),discrepancy_mae_db=abs(err).mean(),discrepancy_max_abs_db=max(abs(err)),
                    response_change_mae_db=abs(err_response).mean(),response_change_max_abs_db=max(abs(err_response)),n_abs_over_005=int((abs(err)>.005).sum()),
                    n_response_over_005=int((abs(err_response)>.005).sum()))
                checks.append(check)
                def compare(old,cur):
                    if sel not in old:return
                    z=old[sel];d={k:abs(float(v)-float(cur[k])) for k,v in z.items() if k not in ('board','scope','scenario','level') and v}
                    assert max(d.values())<1e-9,(sel,d)
                    reg.append(dict(**statistics,table='resolution' if old is old_check else 'summary',fields=len(d),max_delta=max(d.values())))
                compare(old_check,check)
                if board=='all_entries':continue
                ref=pair['h28w'][j,index['Z1778']];p=lambda v:np.quantile(v,.95)
                score=dict(**statistics,level='h28w',mean_db=current.mean(),p95_db=p(current),p99_db=np.quantile(current,.99),max_db=max(current),worst_route=u+1,
                   mean_shift_db=diff.mean(),p95_shift_db=p(current)-p(nominal),max_shift_db=max(current)-max(nominal),max_route_change_db=diff[r],
                   largest_change_route=r+1 if abs(diff[r])>0 else None,mean_abs_change_db=abs(diff).mean(),p95_abs_change_db=p(abs(diff)),
                   improvement_mean_vs_Z1778_db=ref.mean()-current.mean(),improvement_p95_vs_Z1778_db=p(ref)-p(current),
                   improvement_worst_vs_Z1778_db=max(ref)-max(current),n_abs_resolution_over_005=check['n_abs_over_005'],n_response_over_005=check['n_response_over_005'])
                compare(old_summary,score)
                scores.append(score)
                if board not in PRIORITY:continue
                for route,i in enumerate(ix):
                    selected.append(dict(board=board,scope=scope,scenario=case,route=route+1,index=int(i),h24w_db=coarse[route],h28w_db=current[route],
                        delta_from_nominal_db=diff[route],resolution_error_db=err[route],response_error_db=err_response[route]))
                for k in sorted({int(v) for v in np.argsort(-abs(diff))[:5] if diff[v]!=0}|{u}):
                    tails.append(dict(**statistics,route=k+1,hash=lib[ix[k]]['route_hash'],nominal_db=nominal[k],actual_db=current[k],shift_db=diff[k],
                                   resolution_error_db=err[k],response_error_db=err_response[k],highest_actual_db=bool(k==u)))
    assert sum(r['table']=='summary' for r in reg)==len(old_summary)
    assert sum(r['table']=='resolution' for r in reg)==len(old_check)
    cwrite('wave_scenario_summary.csv',scores)
    cwrite('wave_resolution.csv',checks)
    cwrite('wave_board_tails.csv',tails)
    cwrite('wave_selected_values.csv.gz',selected)
    cwrite('wave_reference_checks.csv',reg)
    cwrite('wave_conditions.csv',[dict(scenario=k,definition=v,paired_complete=k in aligned,scope='Uniform conditional response, no re-optimization or yield model') for k,v in SCENARIOS.items()])
    for tag in PRIORITY:
        for scope in SCOPES:
            items=[r for r in scores if r['board']==tag and r['scope']==scope]
            row=dict(board=tag,scope=scope,aligned_scenarios=len(items))
            for k in ('mean_db','p95_db','p99_db','max_db','improvement_mean_vs_Z1778_db','improvement_worst_vs_Z1778_db'):
                hi=max(items,key=lambda x:x[k]);lo=min(items,key=lambda x:x[k])
                row.update({k+'_low':lo[k],k+'_low_case':lo['scenario'],k+'_high':hi[k],k+'_high_case':hi['scenario']})
            wide.append(row)
    cwrite('wave_board_ranges.csv',wide)
    return dict(boards=len(index),scenarios=aligned,selected_boards=PRIORITY,independent_resolution_records=len(checks),
       replayed_legacy_statistics=len(reg),maximum_old_summary_difference=max(v['max_delta'] for v in reg),result_rows=len(scores))
def main():
    spec,lib,by=library();ctrl,science=controls()
    assert len(ctrl)==3
    selected=select(lib)
    values,count=readback(spec,lib,by,science)
    report=reduce_boards(values,selected,lib)
    cwrite('wave.science.csv',science)
    status=dict(utc=utc(),underlying_model='Independent spectral forward field model with coherent propagation. No RSoft solve, no directional XT or yield claim.',
        archived_and_new=count,raw_unique_cases=sum(count[k] for k in ('legacy_raw','new_independent')),
        missing_at_reduction=count['pending'],control_jobs=len(ctrl),**report)
    jwrite('WAVE_SUMMARY.json',status)
    print(status)
if __name__=='__main__':main()
