"""Read-only compatibility analysis of old/new native outputs, and physically paired V50.
Only finite, aligned raw data are compared. A compatibility pass is not a grid pass.
"""
from prepare_migration import P, S, R, V, sha
from pathlib import Path
import json, csv, re, sys
import numpy as np
sys.dont_write_bytecode=True
sys.path.insert(0,str(V/'scripts'))
import postbeam as pb
from common import cwrite, jwrite

def readmon(p):
    with p.open('rt',encoding='ascii',errors='replace') as f:
        header=[]
        for line in f:
            if re.match(r'^\s*[-+]?(?:\d+\.\d*|\d+)(?:[Ee][+-]?\d+)?\s',line):
                header.append(None)
                break
            header.append(line)
    assert header[-1] is None
    table=np.loadtxt(p,skiprows=len(header)-1)
    assert table.ndim==2 and table.shape[1] in [5,8] and len(table)>=2
    assert np.isfinite(table).all() and table[:,1:5].min()>=0 and table[0,0]==0
    assert np.diff(table[:,0]).min()>0
    assert 'TOTAL_POWER' in ''.join(header[:-1]) and ''.join(header[:-1]).count('FILE_POWER')==3
    return table
def cross_check(d,task):
    past=json.loads((d/'archive.json').read_text()); old=S/past['raw']; arc=past['execution']
    assert arc['args']==task['cmd'][1:]
    for name,h in dict(arc['basis_sha256'],**{'design.ind':arc['design_sha256']}).items():
        assert sha(d/name)==h==sha(old/name)
    for name in ('out.mon','out.fld'):
        assert sha(old/name)==arc['outputs'][name] and sha(d/name)==task['outputs'][name]
    a,b=(readmon(k/'out.mon') for k in (old,d))
    assert a.shape==b.shape and np.array_equal(a[:,0],b[:,0])
    x,y,u,z=pb.read_field(old/'out.fld');xx,yy,w,zz=pb.read_field(d/'out.fld')
    assert u.shape==w.shape and np.array_equal(x,xx) and np.array_equal(y,yy) and abs(z-zz)<.01
    c=np.vdot(u,w)/np.sqrt(np.vdot(u,u).real*np.vdot(w,w).real)
    pdiff=float(np.max(abs(a[:,1:5]-b[:,1:5])))
    old_p,new_p=[pb.powers(m) for m in (a,b)]
    # comparing an odd-only control by fundamental loss would be meaningless
    odd=d.name=='v_odd'; launch_k=3 if odd else 1
    delta=float(np.max(abs(pb.db(new_p[-1,int(odd):],old_p[-1,int(odd):]))))
    peak_excess=float(max(np.max(new_p[:,1]-new_p[:,2]),np.max(new_p[:,2])-1))
    phase=None
    if b.shape[1]==8:
        m=a[:,[1,3,4]]>=1.e-5
        phase=float(np.max(abs((b[:,5:8][m]-a[:,5:8][m]+180)%360-180)))
    log=(d/'log.txt').read_text(errors='replace') if (d/'log.txt').exists() else ''
    findings=re.findall('.*(?:error:|fatal|license checkout failed|license error|not authorized|invalid symbol).*',log,re.I)
    ok=bool(not findings and pdiff<=.0005 and delta<=.0005 and abs(c)**2>.999995 and peak_excess<=.0005 and b[0,launch_k]>.9999 and (phase is None or phase<=.05))
    return dict(case=d.name,old_ledger_path=past['raw'],new_path=d.relative_to(R).as_posix(),
         input_sha=sha(d/'design.ind'),old_monitor_sha=sha(old/'out.mon'),new_monitor_sha=sha(d/'out.mon'),
         old_field_sha=sha(old/'out.fld'),new_field_sha=sha(d/'out.fld'),rows=len(a),launch_mode='x_odd' if odd else 'fund',
         input_overlap=b[0,launch_k],peak_power_excess=peak_excess,mon_max_abs_delta=pdiff,port_max_abs_delta_dB=delta,
         aligned_max_phase_delta_deg=phase,exit_field_overlap=abs(c)**2,complex_global_phase_deg=np.angle(c,deg=True),
         end_fund=float(new_p[-1,0]),end_guided=float(new_p[-1,1]),end_window=float(new_p[-1,2]),
         elapsed_s=task['elapsed'],historical_elapsed_s=arc['elapsed_s'],log_flags=findings,
         compatibility=ok,state='PARTIALLY_VALIDATED' if ok else 'UNCONVERGED')
def verify():
    out=[];errors=[]
    for d in sorted((P/'jobs').glob('v_*')):
        if not (d/'task.json').exists():continue
        t=json.loads((d/'task.json').read_text())
        if t.get('state')!='COMPLETED':continue
        try:out.append(cross_check(d,t))
        except Exception as e:
            errors.append(dict(case=d.name,error=repr(e)))
    if out:
        cwrite(P/'migration_compatibility.csv',out)
        cwrite(P/'migration.science.csv',[dict(id='bpm_'+r['case'],status=r['state'],
          evidence=(P/'migration_compatibility.csv').relative_to(R).as_posix(),
          reason='跨版本同输入、同坐标功率和末面复场对照，未独立判定离散收敛。') for r in out])
    summary=dict(passed=sum(r['compatibility'] for r in out),n=len(out),expected=6,errors=errors,
        method='2020.03 and 2026 identical input, CLI arguments and numeric monitor sampling. Max power delta <=5e-4, normalized field overlap >0.999995, port drift <=0.0005 dB, launch >0.9999, max phase drift at old power >=1e-5 <=0.05 deg. No estimate of continuum error.')
    if {'v_V50A','v_V50D'}<={r['case'] for r in out}:
        a,d=(pb.powers(readmon(P/'jobs'/('v_V50'+tag)/'out.mon')) for tag in 'AD')
        loss=pb.db(d[-1]/d[0],a[-1]/a[0]);old=next(r for r in pb.cread(V/'03_real_geometry_simulations/vertical_laboratory.csv') if r['id']=='V50')
        summary['V50']={sc:dict(new_db=float(loss[i]),old_db=float(old[sc+'_db']),delta_db=float(loss[i])-float(old[sc+'_db'])) for i,sc in enumerate(('fund','guided','window'))}
    jwrite(P/'migration.json',summary)
    print(json.dumps(summary,ensure_ascii=False,indent=2))
if __name__=='__main__':verify()
