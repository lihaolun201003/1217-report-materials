"""Read back every modal projection and its hash, check references and formal-release exclusions."""
from pathlib import Path
import run_complex as m
import csv, hashlib,json,numpy as np
def main():
    records=[]
    for f in (m.HERE/'cases').glob('*.json'):
        r=json.loads(f.read_text(encoding='utf8'));records.append(r)
        assert r['input_sha256'][:16] in f.stem
        arr=np.asarray(r['modal_amp_pair_control']);assert arr.shape==(3,2,2)
        p=(arr**2).sum(axis=2)
        check=np.array([r[k] for k in ['cross_00_pair_control','cross_odd_x_pair_control','cross_odd_y_pair_control']])
        np.testing.assert_allclose(p,check,rtol=5e-13,atol=1e-300)
        np.testing.assert_array_less(np.asarray(r['whole_window_pair_control']),1.000001)
        assert all(v>=0 for v in r['whole_window_pair_control'])
    rows=[]
    for f in ['vertical_crossing_coupling.csv','transition_neighbour_coupling.csv']:
        rows+=m.read_csv(m.L/f)
    B=[r for r in rows if r['evidence']=='B']
    assert set(r['case'] for r in B)=={'cross_h10_a5_x0','native_5deg_h10_594um'}
    assert next(r for r in B if r['case']=='cross_h10_a5_x0')['matched_native_500um_pair']
    assert len(m.read_csv(m.HERE/'native_projection_controls.csv'))>=5
    assert any(r['structure']=='multi_neighbour_rise' and r['evidence']=='D' for r in rows)
    for r in rows:
        assert r['absolute_directional_power_grade']=='E' and r['v2_release']=='False'
        for k in ['source_coarse','source_fine','source_reciprocal']:
            fn=r.get(k)
            if fn and fn.startswith(('complex','multi','fem')):
                assert (m.L/fn).is_file()
    assert len(set(v['input_sha256'] for v in records))==len(records)==58
    opt=[r for r in rows if r['geometry'].startswith(('actual finite','G4 actual')) and r.get('source_reciprocal')]
    length=m.read_csv(m.HERE/'longitudinal_window_sensitivity.csv');assert len(length)==6
    assert all(float(r['pair_over_virtual_db'])<0 and not r['optical_effective_interaction_length_um'] for r in length)
    assert len(m.read_csv(m.HERE/'local_phase_mismatch.csv'))==24
    files=[m.L/n for n in ['vertical_crossing_coupling.csv','transition_neighbour_coupling.csv']]+list(m.HERE.glob('*.py'))+list(m.HERE.glob('*.csv'))
    out=dict(utc=m.utc(),unique_pair_and_single_arm_propagation_configs=len(records),real_geometry_optical_samples=len(opt),real_geometry_optical_ids=[r['case'] for r in opt],
        engineering_candidate_ids=[r['case'] for r in B],grid_config_pair_control_fields=2,sha256={str(f.relative_to(m.L)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files},
        total_propagation_wall_s=sum(v['elapsed_seconds'] for v in records),max_sampled_rss_mib=max(v['rss_mib'] for v in records),min_free_gib=min(v['free_gib'] for v in records),min_free_disk_gib=min(v['disk_free_gib'] for v in records),numerical_workers_per_propagation=1,native_solver_launches_by_independent_scalar_script=0,matched_native_configurations=len(m.read_csv(m.HERE/'native_projection_controls.csv')),
        validation='raw complex powers, passive whole-window power, unique hashes, scientific classifications, linked paths, controls, finite window and tangent-phase rows checked')
    m.dump(m.HERE/'L2_L4_verification.json',out)
    print(json.dumps({k:v for k,v in out.items() if k!='sha256'}))
if __name__=='__main__':main()
