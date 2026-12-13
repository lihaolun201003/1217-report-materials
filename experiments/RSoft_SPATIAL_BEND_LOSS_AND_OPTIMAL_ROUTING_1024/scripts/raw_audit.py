"""Cross-index a portable release without access to the simulator or raw disk.
Verify every file accounting entry and join each adopted paired monitor and
control to an individual successful run. Count rejected attempts explicitly.
"""
from common import *
from collections import defaultdict,Counter
from pathlib import PurePosixPath
import gzip,re
E=ROOT/'evidence'
D=ROOT/'03_real_geometry_simulations'
AUD=E/'audit'
SOLVERS={'bsimw32.exe','fullwave.exe','femsim.exe'}
def native_index(early):
    ledger=cread(ROOT/'native_simulation_ledger.csv')
    cases={r['attempt_dir']:r for r in ledger}
    assert len(cases)==len(ledger)
    meta=jread(E/'native_inventory.json')
    assert len(cases)==meta['attempts'] and meta['hash_issues']==0
    assert not cread(E/'native_hash_issues.csv')
    if not early:assert meta['full_hash_readback'] and meta['final_snapshot'] and not meta['unsealed']
    count=Counter();vol=Counter();n=Counter();b=Counter();base=defaultdict(dict)
    pivots=set();paths=set()
    with gzip.open(E/'native_files.csv.gz','rt',encoding='utf-8') as f:
        for a in csv.DictReader(f):
            k=a['path'];v=PurePosixPath(k);h=a['sha256'];z=int(a['bytes'])
            assert not v.is_absolute() and '..' not in v.parts and '\\' not in k and k not in paths and z>=0
            assert re.fullmatch('[0-9a-f]{64}',h)
            paths.add(k);count[v.parts[0]]+=1;vol[v.parts[0]]+=z
            root=v.parent.as_posix()
            if v.name=='execution.json':pivots.add(root)
            if root in cases:
                n[root]+=1;b[root]+=z;base[root][v.name]=h
    assert cases.keys()==pivots and dict(count)==meta['n_files'] and dict(vol)==meta['logical_size_B']
    work=cread(E/'workload.csv')
    assert sum(int(r['n']) for r in work)==len(ledger)
    assert abs(sum(float(r['aggregate_process_h']) for r in work)*3600-math.fsum(float(r['elapsed_s'])for r in ledger))<1.e-6
    rejected=set()
    counters=defaultdict(lambda:Counter())
    for key,r in cases.items():
        assert int(r['n_files'])==n[key] and int(r['n_bytes'])==b[key]
        assert r['solver'].lower() in SOLVERS and r['start_utc']<=r['end_utc']
        for label,col in [('design.ind','design_sha256'),('execution.json','execution_sha256'),
                ('out.mon','monitor_sha256'),('out.ipf','index_sha256'),('out.nef','neff_sha256'),
                ('out.tmn','transient_sha256'),(r.get('final_field') or 'out.fld','final_field_sha256')]:
            if r.get(col):assert r[col]==base[key][label],(r['case'],col)
        data=counters[r['solver'].lower()];data['attempts']+=1
        if r['launcher_success']!='True' or r['disposition'].endswith('_rejected'):
            rejected.add(key);data['flagged']+=1
        if r['launcher_success']=='True':
            assert r['rc']=='0' and r['error_count']=='0' and not r['missing']
            data['launcher_checks_ok']+=1
        if r['job_kind']=='index':data['index']+=1
    failures=cread(E/'native_failures.csv')
    assert rejected=={r['attempt_dir'] for r in failures}
    verdict=dict(solvers=dict(counters),attempts=len(ledger),files=len(paths),logical_bytes=sum(b.values()),
        total_indexed_bytes=sum(vol.values()),flagged=len(rejected),by_disposition=Counter(r['disposition'] for r in failures),
        process_hours=math.fsum(float(r['elapsed_s'])for r in ledger)/3600)
    return cases,base,verdict

def join(cases,base):
    rows=cread(D/'beam_pairs.csv')+cread(D/'vertical_laboratory.csv')
    used=set();out=[]
    signatures=set()
    for r in rows:
        lab='ref_folder' in r
        subj=r['folder'] if lab else r['path'];ref=r['ref_folder'] if lab else r['ref_path']
        device=cases[subj];control=cases[ref]
        for item in (device,control):
            assert item['rc']=='0' and item['launcher_success']=='True'
            assert not item['disposition'].endswith('_rejected')
            assert item['series'] in ('beam_mode','lab') and item['solver'].lower()=='bsimw32.exe'
            assert item['global_launch_type']=='LAUNCH_FILE' and item['global_launch_file']=='basis0.dat'
            assert item['incident_sha256']==item['linked_basis0_sha256']==base[item['attempt_dir']]['basis0.dat']
            signatures.add(item['incident_sha256'])
        assert subj not in used and ref!=subj;used.add(subj)
        assert device['solver_sha256']==control['solver_sha256']
        assert device['monitor_sha256']==r['mon_sha256' if lab else 'monitor_sha256']
        assert device['final_field_sha256']==r['field_sha256']
        if lab:assert control['monitor_sha256']==r['reference_sha256'] and control['final_field_sha256']==r['ref_field_sha256']
        out.append(dict(id=r['id'],tier=r['tier'] if not lab else 'lab',case=subj,straight=ref,
                monitor=device['monitor_sha256'],reference_monitor=control['monitor_sha256'],
                deck=device['design_sha256'],reference_deck=control['design_sha256']))
    assert len(signatures)==1
    cwrite(AUD/'all_pairs_join.csv',out)
    return dict(n=len(rows),references=len(set(r['straight']for r in out)),incident_sha256=next(iter(signatures)))
def supplement(cases,base):
    folder=D/'supplement'
    rows=cread(folder/'monitor_pairs.csv')
    included=cread(folder/'reconciliation.csv')
    specs=jread(folder/'scope.json')
    assert specs['complete_inventory'] and not specs['new_cost_release']
    assert len(rows)==specs['late_pairs']==10 and specs['route_pairs']==4
    assert {x['path'] for x in included if x['state']=='paired_supplement'}=={x['path'] for x in rows}
    assert not {x['path'] for x in rows}.intersection(x['path'] for x in cread(D/'beam_pairs.csv'))
    flight=jread(E/'dispatch_audit.json');stop=flight['freeze_utc']
    assert flight['sealed'] and flight['post_stop_launches']==0
    checks=[];worst=0.
    for r in rows:
        k=r['path'];c=r['ref_path']
        rec=cases[k];control=cases[c]
        for item in (rec,control):
            assert item['start_utc']<=stop and item['rc']=='0' and item['launcher_success']=='True'
            assert not item['disposition'].endswith('_rejected')
            assert item['incident_sha256']==item['linked_basis0_sha256']==base[item['attempt_dir']]['basis0.dat']
        assert rec['design_sha256']==r['design_sha256'] and rec['solver_sha256']==control['solver_sha256']
        assert r['monitor_sha256']==rec['monitor_sha256'] and r['reference_sha256']==control['monitor_sha256']
        assert r['field_sha256']==rec['final_field_sha256']
        f=folder/'rows'/(r['id']+'_'+r['tier']+'.npz')
        assert r['snapshot_sha256']==sha(f)
        with np.load(f,allow_pickle=False) as a:
            b=a['exit'];z=a['straight']
            assert b[0]==z[0] and a['entrance'][1]>.99 and a['reference_entrance'][1]>.99
            for label,ii in [('fund_db',[1]),('guided_db',[1,3,4]),('window_db',[2])]:
                y=10*math.log10(math.fsum(z[ii])/math.fsum(b[ii]))
                worst=max(worst,abs(y-float(r[label])))
        checks.append(dict(id=r['id'],tier=r['tier'],case=k,straight=c,deck=rec['design_sha256'],
          reference_deck=control['design_sha256'],snapshot=f.relative_to(ROOT).as_posix(),sha256=r['snapshot_sha256'],
          monitor=r['monitor_sha256'],reference_monitor=r['reference_sha256']))
    assert worst<1.e-11,worst
    cwrite(AUD/'supplement_pairs_join.csv',checks)
    return dict(n=len(rows),references=len({r['ref_path'] for r in rows}),worst_delta_db=worst,
        input_to_release=False,channels=['fund','guided','window'])
def aux():
    groups=Counter();size=Counter();seen=set()
    info=jread(E/'auxiliary_inventory.json')
    assert info['final_snapshot'] and not info['changed_during_read']
    with gzip.open(E/'auxiliary_files.csv.gz','rt',encoding='utf-8') as f:
        for a in csv.DictReader(f):
            p=PurePosixPath(a['path'])
            assert not p.is_absolute() and '..' not in p.parts and a['path'] not in seen
            seen.add(a['path'])
            k=p.parts[0] if len(p.parts)>1 else '_logs'
            groups[k]+=1;size[k]+=int(a['bytes']);assert re.fullmatch('[a-f0-9]{64}',a['sha256'])
    assert dict(groups)==info['n_files'] and dict(size)==info['logical_size_B']
    return dict(files=len(seen),logical_bytes=sum(size.values()))
def main(early):
    cases,base,result=native_index(early)
    if not early:
        result['paired']=join(cases,base)
        result['supplement']=supplement(cases,base)
        result['auxiliary']=aux()
        jwrite(AUD/'native_index.json',result)
    print(result)
if __name__=='__main__':main('--early' in sys.argv)
