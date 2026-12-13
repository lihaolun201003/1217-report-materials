"""Identify the effect of boundary keywords by their measured response.
All keys are tested on the same short radiating field. A valid numerical
process alone does not establish which boundary condition was selected.
"""
from xt_native import execute_aux
from beam import make,exact_source
from postbeam import *
import argparse
D=CV/'boundaries'
LABELS=['BC_STBC','BC_FTBC','BC_TBC','BC_DIRICHLET','BP_PML','BC_PML']
def probe(name,run=False):
    # Narrow, non-production test problem to force measurable radiation.
    raw=exact_source(make([[400.,1./3500,0.]],dx=.35,dz=1.,pad=10.5,lead=0.,bc=name))
    raw=raw.replace(b'slice_output_format = OUTPUT_AMPLITUDE',b'slice_output_format = OUTPUT_NONE')
    args=['monitor_step_size=1'];desc=dict(symbol=name,test='invalid_for_budget',length_um=400.)
    if run:
        d,m=execute_aux('boundary_'+name,raw,desc,args=args,label='bpm_logic')
    else:
        f,=[p for p in (S/'bpm_logic'/('boundary_'+name)).glob('*/attempt-*/execution.json') if jread(p)['design_sha256']==sha(raw)]
        d,m=f.parent,jread(f)
    D.mkdir(exist_ok=True,parents=True)
    (D/(name+'.ind')).write_bytes(raw)
    r=dict(symbol=name,rc=m['rc'],successful=m['success'],design_sha=sha(d/'design.ind'),raw_dir=d.relative_to(S).as_posix())
    if not m['success']:return r
    a=read_monitor(d)
    assert abs(a[-1,0]-400.)<1e-6
    b=read_field(d/'out.fld')
    r.update(fund=a[-1,1],window=a[-1,2],odd=a[-1,3]+a[-1,4],nx=len(b[0]),ny=len(b[1]),monitor_sha=sha(d/'out.mon'),field_sha=sha(d/'out.fld'))
    return r
def do(run):
    rows=[]
    for label in LABELS:
        r=probe(label,run)
        r['same_as']=next((v['symbol'] for v in rows if v.get('monitor_sha')==r.get('monitor_sha') and v.get('field_sha')==r.get('field_sha') and r['successful']),None)
        print(utc(),label,r['rc'],r.get('window'),r.get('same_as'),flush=True)
        rows.append(r);cwrite(D/'selectors.csv',rows)
    return rows
if __name__=='__main__':do('--run' in sys.argv)

