"""Pair a deployed BeamPROP 2026 run with exact straight samples and independently reproject terminal modes."""
from audit_common import *
sys.dont_write_bytecode=True
for bind in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[bind]='1'
R=D.parent
B=R/'06_SPATIAL_BEND_CONVERGENCE'
sys.path[:0]=[str(S/'scripts'),str(B)]
import postbeam as pb,verify_migration as vm
import numpy as np
pb.BASIS=B/'jobs/v_even'
pb.read_monitor=lambda d:vm.readmon(d/'out.mon')
def main(path):
    path=path.resolve()
    assert path.is_relative_to(D/'extra_native')
    r=jread(path/'pairing.json');a=R/r['solver_cwd'];b=R/r['ruler_cwd']
    s=r['settings'];meta=jread(a/'case.json');ref=jread(b/'case.json')
    assert meta['settings']==s
    assert sha(a/'design.ind')==r['design_sha256']==meta['design_sha256']
    assert sha(b/'design.ind')==r['ruler_ind_sha256']==ref['design_sha256']
    assert meta['sequence_sha256']==r['sequence_sha256']
    assert s['length_um']<=ref['settings']['length_um']
    assert all(s[k]==ref['settings'][k] for k in ('pad','dx','dz'))
    assert ref['cmd'][6:]==meta['cmd'][6:]==['monitor_step_size='+str(s['dz'])]
    for x,h in r['basis_sha256'].items():assert sha(pb.BASIS/x)==sha(a/x)==sha(b/x)==h
    m=pb.compare(a,b,100,s['length_um'],s['dz'])
    m={k:(v.item() if isinstance(v,np.generic) else v) for k,v in m.items()}
    assert all(math.isfinite(v) for v in m.values())
    assert m['input_fund']>.99999 and abs(m['z_error_um'])<=1.02*s['dz']+.1,m
    q=dict(input_above_099999=m['input_fund']>.99999,nonnegative_modal_power=m['max_power_excess']<1.e-4,
       stable_exit_fund=m['monitor_shift_fund_db']<=.005,stable_exit_guided=m['monitor_shift_guided_db']<=.005,
       reprojection_shape_fund=abs(m['normalized_shape_fund_db'])<=.005,reprojection_shape_guided=abs(m['normalized_shape_guided_db'])<=.005)
    out=dict(pairing_sha=sha(path/'pairing.json'),solver_id=r['solver_id'],ruler_id=r['ruler'],solver_mon_sha=sha(a/'out.mon'),solver_fld_sha=sha(a/'out.fld'),
        ruler_mon_sha=sha(b/'out.mon'),metrics=m,single_tier_checks=q,single_tier_all_pass=all(q.values()),utc=utc())
    jwrite(str((path/'measurement.json').relative_to(D)),out)
    print('OK',r['id'],m['fund_db'],m['guided_db'],q)
if __name__=='__main__':main(Path.cwd())
