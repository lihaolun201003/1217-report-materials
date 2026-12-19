"""Rebuild the legacy launch-width pilot and its later calibrated replacement.
Register the eight absent legacy roles with matched corrections and historical witnesses.
"""
from audit_common import *
import shutil
sys.dont_write_bytecode=True
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
sys.path.insert(0,str(S/'scripts'))
import xt_native as old
import xt_calibrated as new
from extra_native import BASIS,linkbases,fixed
R=D.parent
HOME_X=D/'xt_recovery'
def doctor():
    g=old.cases();archive={}
    index=[]
    for label,builder in [('xt_native',old.design),('xt_normal',new.corrected)]:
        for path in sorted((RAW/label).glob('bp*/*/attempt-*/execution.json')):
            receipt=jread(path);d=path.parent;data=receipt['data']
            if data.get('case') not in g:continue
            cfg=tuple(data[k] for k in ('case','dx','dz','pad','pade','active'))
            name,h,t,p,k,on=cfg
            deck=builder(g[name],h,t,p,on,k)
            assert sha(deck)==sha(d/'design.ind')==receipt['design_sha256']
            assert receipt['success'] and receipt['basis_sha256']==BASIS
            assert sha(d/'out.mon')==receipt['outputs']['out.mon']
            assert sha(d/'out.fld')==receipt['outputs']['out.fld']
            archive[label,cfg]=dict(path=str(d),receipt_sha=sha(path),monitor_sha=receipt['outputs']['out.mon'],deck_sha=receipt['design_sha256'])
    assert len(archive)==36
    for h,dz,pad,k,names in [(.35,.5,21,0,['637_75','741_713','178_391','391_178']),
            (.25,.25,24,0,['637_75','741_713']),(.25,.5,24,0,['178_391','391_178']),
            (.25,.25,24,1,['637_75','741_713']),(.25,.5,28,0,['178_391'])]:
        for n in names:
            for on in (False,True):
                original=(n,h,dz,pad,k,on);revised=(n,h,dz,pad,2 if k==1 else k,on)
                source=archive.get(('xt_native',original));corrected=archive['xt_normal',revised]
                index.append(dict(case=n,grid_um=h,dz_um=dz,pad_um=pad,original_pade=k,corrected_pade=revised[4],active=on,
                   original_design_sha=sha(old.design(g[n],h,dz,pad,on,k)),original_witness=source,corrected_witness=corrected,
                   original_state='HISTORICAL_NATIVE' if source else 'HISTORICAL_MISSING',
                   corrected_role='Matches requested order' if k!=1 else 'Padé 2 revision, not the requested Padé 1'))
    assert len(index)==22 and sum(x['original_witness'] is None for x in index)==8
    cwrite('xt_old_22_roles.csv',index)
    return g,archive
def pending():
    geometry,archive=doctor()
    jobs=[];knots=[];digest=set();specs=[]
    for name,c in geometry.items():
        oblique=c['active_axis_angle_deg']>1e-5
        dz=.25 if oblique else .5
        records=[('norm_c',.35,.5,21,0,'corrected'),('norm_m',.25,dz,24,0,'corrected')]
        if oblique:
            records.extend([('old_p1',.25,dz,24,1,'legacy'),('file_p1',.25,dz,24,1,'file_lab_width'),
                ('norm_p1',.25,dz,24,1,'corrected'),('norm_p2',.25,dz,24,2,'corrected')])
        elif name=='178_391':
            records.extend([('old_w',.25,dz,28,0,'legacy'),('norm_w',.25,dz,28,0,'corrected')])
        else:records.append(('old_m',.25,dz,24,0,'legacy'))
        records.append(('norm_f',.175,.25,24.5,0,'corrected'))
        for code,h,t,pad,order,mode in records:
            group=name+'_'+code;prefix='audit_xt_'+group
            attempts=[];card=dict(group=group,case=name,description=code,dx=h,dz=t,pad=pad,pade=order,mode=mode,
              board=c['tag'],length_um=c['L'],source=c['source'],other=c['other'],separation_um=c['local_gap_um'],
              reversed_arm=c['passive_path_reversed'],angle=c['physical_directed_angle_deg'],basis_sha=BASIS,placement=uid(c))
            for active in (False,True):
                if mode=='corrected':b=new.corrected(c,h,t,pad,active,order)
                else:
                    b=old.design(c,h,t,pad,active,order)
                    if mode=='file_lab_width':b=old.exact_source(b)
                cfg=(name,h,t,pad,order,active)
                prev=archive.get(('xt_normal' if mode=='corrected' else 'xt_native',cfg)) if mode!='file_lab_width' else None
                if mode=='legacy':assert not prev
                if prev:assert prev['deck_sha']==sha(b)
                assert sha(b) not in digest
                digest.add(sha(b))
                d=HOME_X/(group+str(int(active)));d.mkdir(exist_ok=True,parents=True)
                linkbases(d);fixed(d/'design.ind',b)
                task=prefix+str(int(active));active_sign=1 if active else 0
                tag='legacy_gap' if mode=='legacy' else 'paired_2026_replay' if prev else 'new_control'
                job=dict(id=task,lane='cpu',cmd=['bsimw32.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1','monitor_step_size='+str(t)],
                    cwd=d.relative_to(R).as_posix(),expects=['out.mon','out.fld'],priority=23.42+(1 if code=='norm_f' else 0),threads=1,ram=155,timeout=36000,deps=[])
                entry=dict(**card,id=task,active=active,role=tag,deck_sha=sha(b),previous=prev,cwd=job['cwd'])
                fixed(d/'case.json',(json.dumps(entry,ensure_ascii=False,indent=2)+'\n').encode())
                jobs.append(job);attempts.append(entry);knots.append(entry)
            out=HOME_X/('compare_'+group);out.mkdir(exist_ok=True,parents=True)
            fixed(out/'pair.json',(json.dumps(attempts,ensure_ascii=False,indent=2)+'\n').encode())
            jobs.append(dict(id='audit_xt_compare_'+group,lane='post',cmd=['python','-B','../../xt_reduction.py','--pair'],cwd=out.relative_to(R).as_posix(),
                 expects=['analysis.json'],priority=19.1,threads=1,ram=155,timeout=3600,deps=[x['id'] for x in attempts]))
    assert sum(r['role']=='legacy_gap' for r in knots)==8
    cwrite('xt_recovery_plan.csv',knots)
    report=dict(count=len(knots),roles=Counter(x['role'] for x in knots),original_22_missing=8,corrected_22_complete=22,
        archive_sources={name:sha(S/'scripts'/name) for name in ('xt_native.py','xt_calibrated.py','postbeam.py')},modes=BASIS,
        purpose='Launch-width and grid controls with the original local centerlines. No absolute receiving power inferred from the primary port.')
    jwrite('XT_RECOVERY.json',report)
    raw=''.join(json.dumps(v,separators=(',',':'))+'\n' for v in jobs).encode()
    fixed(D/'xt_recovery.pending.jsonl',raw)
    if '--publish' in sys.argv:
        assert (D/'xt_reduction.py').exists()
        fixed(D/'xt_recovery.queue.jsonl',raw)
    print(len(jobs),report['roles'])
if __name__=='__main__':pending()
