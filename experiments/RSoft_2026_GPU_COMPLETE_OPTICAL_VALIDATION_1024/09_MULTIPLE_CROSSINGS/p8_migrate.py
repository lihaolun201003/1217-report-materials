"""Exact 2020.03 to 2026 project replays. The launch and output arms are unchanged."""
from p8_measure import *
def make():
    jobs=[];manifest=[]
    ledger={r['attempt_dir']:r for r in rows(S/'native_simulation_ledger.csv')}
    for event in ['581','29']:
        for grid,dx,dz,curved in [('m',.25,.35,'True'),('s',.25,.35,'False'),('f',.175,.175,'True')]:
            if event=='581':
                v,=[r for r in rows(PC/'curved/event_581.csv') if r['source']=='a' and r['tilt']=='True' and r['span']=='26' and r['curved']==curved and float(r['dx'])==dx and float(r['dz'])==dz]
                files=[v['control'],v['raw']]
            else:
                rows29=[r for r in rows(PC/'curvature_panel/native/ports.csv') if r['tag']=='jG4_29a' and r['span']=='26' and r['curved']==curved and float(r['dx'])==dx and float(r['dz'])==dz]
                files=[next(r['path'] for r in rows29 if r['pair']==flag) for flag in ('False','True')]
            labels=[]
            for i,rel in enumerate(files):
                folder=RAW/rel
                rec=ledger[rel];x=jread(folder/'execution.json')
                assert x['success'] and x['design_sha256']==sha(folder/'design.ind')==rec['design_sha256']
                assert sha(folder/'out.mon')==rec['monitor_sha256']
                assert sha(folder/'out.fld')==rec['final_field_sha256']
                assert sha(folder/'execution.json')==rec['execution_sha256']
                bases={f:folder/f for f in x['basis_sha256']}
                assert {k:sha(p) for k,p in bases.items()}==x['basis_sha256']
                label='m'+event+'_'+grid+str(i)
                meta=dict(event=event,alias='variable_radius_508' if event=='29' else '',incident=723 if event=='581' else 108,
                     old_attempt=str(folder),legacy_engine=x['solver_sha256'],legacy_monitor=rec['monitor_sha256'],legacy_final_field=rec['final_field_sha256'],
                     pair=bool(i),geometry='real' if curved=='True' else 'tangent',grid=grid,dx=dx,dz=dz)
                jobs.append(native(label,(folder/'design.ind').read_bytes(),bases,meta,x['args'],
                    dict(m=16.01,s=16.25,f=17.3)[grid]+i*.001,ram=145 if grid=='f' else 105))
                labels.append(label);manifest.append(dict(job='p8_'+label,**meta))
            jobs.append(after('check_'+labels[0][:-1],['p8_migrate.py','check',*labels],['verification.json'],15.5,['p8_'+v for v in labels]))
    table('migration_inputs.csv',manifest)
    emit('01_migration',jobs)
def check(names):
    now=[];old=[];proof=[]
    for name in names:
        a,s,t=readnew(name)
        src=Path(s['old_attempt'])
        assert sha(src/'out.mon')==s['legacy_monitor'] and sha(src/'design.ind')==s['inputs']['design.ind']
        b=monitor(src/'out.mon')
        assert len(a)==len(b) and [r[0] for r in a]==[r[0] for r in b]
        assert len(a[0])==len(b[0])
        now.append(a);old.append(b)
        proof.append(dict(attempt=name,old_monitor_sha256=s['legacy_monitor'],new_monitor_sha256=t['outputs']['out.mon'],
           same_bytes=s['legacy_monitor']==t['outputs']['out.mon'],maximum_abs_change_per_column=[max(abs(x[i]-y[i]) for x,y in zip(a,b)) for i in range(len(a[0]))]))
    v=contrast(now[1],now[0]);oldv=contrast(old[1],old[0])
    shifts={sc+'_db':v[sc+'_db']-oldv[sc+'_db'] for sc in ('fund','guided','window')}
    out=dict(proof=proof,version_change=shifts,new=v,legacy=oldv,
         migration_pass=bool(v['launch_ok'] and max(abs(v) for v in shifts.values())<=.005 and max(max(p['maximum_abs_change_per_column']) for p in proof)<=.001))
    save(Path.cwd()/'verification.json',out)
    print('migration',out['migration_pass'],shifts,'port_span',v['fund_span_db'])
if __name__=='__main__':
    if len(sys.argv)==1:make()
    else:assert sys.argv[1]=='check';check(sys.argv[2:])

