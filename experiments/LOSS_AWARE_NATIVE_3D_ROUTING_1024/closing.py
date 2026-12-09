"""Prepare the archived configuration, acceptance checks and submission package."""
import hashlib,json,zipfile
from pathlib import Path
from collections import Counter
from study import *
from finish import EX,BANK,identity,collection
def extra():
    runs=collection()
    scans=[]
    for n in ['G4','variable_radius','G6','G7']:
        for theta in (5,10,15,20,30,40,45,60):
            mode='B' if theta==5 else 'C' if theta==45 else 'scan'
            subset=[r for r in runs if r['start']==n and r['mode']==mode and r['theta']==theta]
            ok=[r for r in subset if r['status']=='searched']
            rec=dict(start=n,theta_min=theta,attempted_seeds=len(subset),feasible_seeds=len(ok),unavoidable_events_in_bank=None if ok else min(r['unavoidable_events'] for r in subset))
            if ok:
                r=min(ok,key=lambda x:x['mean_db'])
                m=read(EX/'geometries'/identity(r)/'metrics.json')
                rec.update(seed=r['seed'],routed=m['routes'],routed_fraction=m['routed_fraction'],events=m['events'],min_angle_actual=m['min_angle_deg'],mean_db=m['mean_db'],max_db=m['max_db'])
            scans.append(rec)
    table(EX/'angle_sweep.csv',scans)
    save(ROOT/'experiment_config.json',dict(channel_count=1024,board_side_mm=150,min_radius_mm=15,min_height_pitch_mm=.05,interface_z_mm=[.025,.525],physical_heights=20,alpha_db_cm=.05,mean_ranking_unit='dB per channel',source_profile=str(FROZEN),historical_reference_commits=read(ROOT/'00_baseline_audit/environment.json')['git'],seeds=[17,41,83],height_proposals_per_arm=6000,pilot_calibration_proposals=256,shared_geometry_proposals_per_arm=768,shared_bank_sampled_routes=160,shared_bank_seed=211,geometric_pilot_steps=64,periodic_ledger_check_steps=64,pair_flip_every=5,soft_search_term_sum_db_per_event='0.10 * (max(0,45-theta)/40)^2',full_geometry_checkpoint_steps=[256,512,768],theta_min_deg=[5,10,15,20,30,40,45,60],refinement_seed=20261209,alpha_scenarios_db_cm=[.03,.05,.07],continuous_bridge_half_width_deg=[2,5],xt_contributes_to_il=False,new_rsoft_runs=0))
    figs=[('01_crossings_vs_loss','comparison.csv'),('02_components','comparison.csv'),('03_convergence','03_simulated_annealing and 05_angle_constraint_experiments/runs'),('04_angle_policy','05_angle_constraint_experiments/angle_sweep.csv'),('05_loss_distribution','00_baseline_audit and 04_joint_geometry_optimization/refinement'),('06_best_routes_3d','08_best_solutions/routes_l3d.json')]
    table(ROOT/'09_figures/index.csv',[dict(figure=k+'.png',source=v,script='figures.py') for k,v in figs])
def check():
    records=read(ROOT/'comparison.json')
    assert len(records)==len(rows(ROOT/'comparison.csv'))==210
    assert all(r['routes']==1024 and r['geometry_validation_pass'] for r in records)
    for r in records:
        assert (ROOT/r['validation']).is_file()
        assert (ROOT/r['geometry']).is_file()
    best=read(ROOT/'08_best_solutions/metrics.json')
    assert abs(best['mean_db']-min(r['mean_db'] for r in records))<1e-10
    p=ROOT/'08_best_solutions'
    for filename in ('routes_l3d.json','per_route_loss.csv','crossing_events.csv','validation.json'):
        assert sha(ROOT/filename)==sha(p/filename)
    assert read(p/'validation.json')['independent_11_check_pass']
    assert len(rows(p/'per_route_loss.csv'))==1024 and len(rows(p/'crossing_events.csv'))==1296
    assert read(ROOT/'07_final_validation/portable_replay.json')['maximum_route_replay_error_db']<1e-10
    assert len(list((ROOT/'09_figures').glob('*.png')))==6
    assert len(read(ROOT/'06_sensitivity_analysis/source_scenarios.json'))==11
    assert len(rows(EX/'angle_sweep.csv'))==32
    save(ROOT/'07_final_validation/archive_checks.json',dict(comparison_rows=len(records),stages=dict(Counter(r['stage'] for r in records)),valid_rows=sum(r['geometry_validation_pass'] for r in records),infeasible_runs=len(rows(ROOT/'10_reports/infeasible_runs.csv')),matched_geometry_count=len({r['geometry_id'] for r in records if r['stage']=='matched'}),best_sha256=sha(p/'routes_l3d.json'),best_mean_db=best['mean_db'],independent_raw_checkpoints=len(rows(ROOT/'03_simulated_annealing/raw_checkpoint_reconciliation.csv')),independent_11_checks=read(p/'validation.json')['independent_11_summary'],root_aliases_verified=True))
def bundle():
    dest=ROOT/'10_reports/LOSS_AWARE_NATIVE_3D_ROUTING_1024.zip'
    receipt=dest.with_suffix('.zip.sha256')
    archive_manifest=ROOT/'MANIFEST.json'
    skip={dest,receipt,archive_manifest}
    files=[p for p in sorted(ROOT.rglob('*')) if p.is_file() and p not in skip and '__pycache__' not in p.parts and '.git' not in p.parts]
    inventory=[dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in files]
    save(archive_manifest,dict(schema='loss-aware-routing-manifest-1',coverage='all study payload files except this manifest, the submission ZIP and its external digest',files=inventory))
    with zipfile.ZipFile(dest,'w',zipfile.ZIP_DEFLATED,compresslevel=4) as z:
        for f in [*files,archive_manifest]:z.write(f,ROOT.name+'/'+f.relative_to(ROOT).as_posix())
    with zipfile.ZipFile(dest) as z:
        assert len(z.namelist())==len(files)+1 and z.testzip() is None
        # Check the actual compressed archive entries against the SHA-256 manifest.
        for item in inventory:
            assert hashlib.sha256(z.read(ROOT.name+'/'+item['path'])).hexdigest()==item['sha256']
    receipt.write_text(sha(dest)+'  '+dest.name+'\n',encoding='ascii')
    print(len(files),'files;',round(dest.stat().st_size/1048576,1),'MiB compressed',flush=True)
if __name__=='__main__':
    extra();check();bundle()

