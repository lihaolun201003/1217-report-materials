"""Extract signed losses from the independent scalar paired integrations."""
from batch import identity
from postbeam import NR,CV
from common import *
import argparse

def catalog(verify=False):
    rows=[]
    for file in sorted((S/'field').glob('*/*/result.json')):
        if file.parent.name.startswith('fab_'):continue  # retained in 12_robustness
        a=jread(file); j=a['job'];x=a['sample'];y=a['reference']
        assert a['key']==identity(j)
        assert abs(x['length_um']-y['length_um'])<1.e-7
        assert abs(x['length_um']-2*j['options']['lead']-sum(v[0] for v in j['sequence']))<1.e-7
        for key in ['fund','guided','window']:
            assert abs(a[key+'_db']+10*math.log10(x[key]/y[key]))<1.e-10
        for d in [x,y]:
            assert abs(d['fund']+d['odd_x']+d['odd_y']-d['guided'])<1.e-11
            assert d['guided']<=d['window']+2.e-9 and d['window']<=1.00000002
        if verify and j['trace']:
            f=file.parent/'trace.npz'
            assert sha(f)==a['trace_sha256']
            with np.load(f) as data:
                trace=data['trace'];field=data['field'];step=data['x_um'][1]-data['x_um'][0]
                assert np.max(trace[:,2:5].sum(1)-trace[:,5])<1.e-8
                assert abs(np.vdot(field,field).real-x['window'])<1.e-7
                assert np.max(abs(data['profile'].sum(2)*step-trace[:,5:6]))<1.e-8
        rows.append(dict(id=j['id'],tier=j['tier'],dx_um=j['options']['dx'],dz_um=j['options']['ds'],pad_um=j['options']['half'],
              absorber_um=j['options']['cap'],lead_um=j['options']['lead'],ncore=j['options']['ni'],nclad=j['options']['no'],
              wavelength_um=j['options']['wave'],width_um=j['options']['core'],law=j['options']['law'],
              length_um=x['length_um']-2*j['options']['lead'],steps=x['steps'],
              end_fund=x['fund'],end_guided=x['guided'],end_oddX=x['odd_x'],end_oddY=x['odd_y'],end_window=x['window'],
              ref_fund=y['fund'],ref_guided=y['guided'],ref_window=y['window'],
              fund_db=a['fund_db'],guided_db=a['guided_db'],window_db=a['window_db'],conversion_db=a['fund_db']-a['guided_db'],
              neff0=x['neff'][0],neff1=x['neff'][1],residual=x['eigen_residual'],odd_odd=x['odd_odd_eigen'],
              elapsed_s=a['elapsed_s'],job_sha256=a['key'],result_sha256=sha(file),trace_sha256=a.get('trace_sha256'),
              path=file.parent.relative_to(S).as_posix()))
    assert len({(v['id'],v['tier']) for v in rows})==len(rows)
    cwrite(NR/'scalar_pairs.csv',rows)
    print('paired scalar solves',len(rows),'min excess',min(v['fund_db'] for v in rows),min(v['guided_db'] for v in rows))
    return rows
if __name__=='__main__':catalog('--verify' in sys.argv)

