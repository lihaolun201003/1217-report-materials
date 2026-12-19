"""Versioned local evidence store, source-level SHA and scope metadata. No raw measurements are imputed."""
from pathlib import Path
import sqlite3,sys,io,datetime,collections
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'17_AUTOMATION'))
from record import *
D=Path(__file__).resolve().parent;B=D/'RSoft_7um_1310nm_OpticalDB_v4.0'
B.mkdir(parents=True,exist_ok=True)
from expanded import manifest
V3=V/'08_optical_database_v3/RSoft_7um_1310nm_OpticalDB_v3.0'
P={int(p.name[:2]):p for p in R.iterdir()if p.is_dir() and p.name[:2].isdigit()}
GROUPS={1:'平面弯',2:'普通升降',3:'空间弯',4:'弯中升降',5:'交叉损耗',6:'方向串扰',7:'层间耦合',8:'模式转换',9:'真实结构及整板',10:'数值误差与适用范围'}
def sheet(c,key,group,path,tier,scope):
 global catalogue,missing
 path=Path(path)
 if not path.exists():
  missing.append(dict(table=key,path=str(path),section=group,reason='数据集尚未发布，无数值补齐。'));return
 buf=path.read_bytes()
 digest=hashlib.sha256(buf).hexdigest()
 stream=csv.DictReader(io.StringIO(buf.decode('utf-8-sig'),newline=''))
 head=list(stream.fieldnames or [])
 if not head:return
 assert len({s.lower()for s in head})==len(head),(key,head)
 assert all('"' not in n and n for n in head)
 # Text IDs, exact source numbers for de-serialization, typed continuous physical columns.
 numeric={t for t in head if t.lower().endswith(('_db','_um','_mm','_nm','_s','_deg','_pct','_rad','_dbm','_fraction','_um2','_um_inv','_linear')) or t in ('h','step','neff','k0','kxx','kyy','kxy','kXX','kXY','kYY','dx','dy','grid','grid_um','Pin','Pout','Pfund','S_re','S_im')}
 c.execute('CREATE TABLE "' +key+'" ('+','.join('"'+n+'" '+('REAL' if n in numeric else 'TEXT')for n in head)+')')
 def records():
  for row in stream:
   assert None not in row,(key,stream.line_num)
   yield tuple(None if row[k] in (None,'','NaN','nan','NA','N/A','inf','-inf','Infinity','-Infinity') else row[k] for k in head)
 c.executemany('insert into "'+key+'" values ('+','.join('?'for _ in head)+')',records())
 n=c.execute('select count(*) from "'+key+'"').fetchone()[0]
 for f in ('id','board','route_id','source','receiver','tier','scope','angle','status','case_id'):
  if f in head:c.execute(f'create index "{key}__{f}" on "{key}"("{f}")')
 rel=path.relative_to(R).as_posix() if path.is_relative_to(R) else str(path)
 rec=dict(table_name=key,section=group,section_zh=GROUPS[group],rows=n,evidence_tier=tier,applies_to=scope,origin=rel,sha256=digest,bytes=len(buf),absolute_board_xt_valid=0)
 catalogue.append(rec)
def sources():
 # The legacy source, new measurements, and eligibility gates are stored as distinct tables.
 yield 'legacy_component',1,V3/'library.csv','mixed_historical','v3.0 nominal engineering library, examine support and metric-specific status'
 yield 'legacy_crossing_budget',5,V3/'frozen_crossings.csv','proxy_historical','Original surrounding layout and route hashes only'
 mapping=[
 (1,6,'36_planar_index','planar_plan','registered','Fine mesh planar design identities, no completion implied'),
 (1,6,'native_2026','component_native','native_2026','Raw native component, reference and scale controls. Select group, geometry and reference.'),
 (1,6,'numeric_observations','component_numerical','independent','Independent scalar propagation with actual geometry and perturbation key'),
 (2,6,'vertical_signed','vertical_reversal','native_mixed','Same physical height and opposite direction, check launch, power and mirrored field'),
 (2,6,'vertical_coverage','vertical_coverage','coverage','Per-control direction, height, transverse and axial sampling'),
 (2,6,'cartesian_boundary_design','vertical_design','registered','Source definition and boundaries only'),
 (3,6,'v4_candidates','loss_candidate','native_mixed','Only eligible_for_replacement=True can update nominal engineering value. No transfer to another route.'),
 (3,6,'registered_grid_789','registered_grids','coverage','All 184 structures by grid and selected extra refinements'),
 (3,6,'convergence','loss_trajectory','native_mixed','Adjacent-grid differences are not absolute accuracy'),
 (3,6,'model_validation','model_check','comparison','Local method comparison only'),
 (3,6,'phase_rotation_diagnostics','phase_control','comparison','Isolated relative phase intervention and measured model disagreement'),
 (3,6,'method_difference_decomposition','method_delta','comparison','Same structure, common basis, methods separate'),
 (4,7,'native_equal_pose','equal_pose','native_mixed','Paired E and F only when both valid'),
 (4,7,'native_sweep_arms','arm_evidence','native_mixed','Single-arm observations retain unmatched cases'),
 (4,7,'traditional_equal_pose','traditional','native_mixed','Matched change of height'),
 (4,7,'installed_site_native','installed_arms','native_mixed','Existing and alternative footprints have different feasibility'),
 (4,7,'site_whole_controls','site_route_controls','native_mixed','Original and alternate site paired by route'),
 (5,0,'crossing_320_reusable_pairs','crossing_320','historical_native','Replayed archive pair, observe protocol, angles and acceptance'),
 (5,0,'crossing_raw_observables','crossing_legacy','historical_native','Legacy observable and power normalization'),
 (5,8,'matching_pairs','crossing_replay','native_2026','Pair and blank in archival convention'),
 (5,8,'roles_summary','crossing_controls','native_2026','Control, input, grid, aperture and tail diagnostics'),
 (5,8,'bp_wide','crossing_bp','native_2026','One-way scalar wide-angle, excludes backward transfer'),
 (5,9,'single_fully_matched','real_single','native_mixed','Actual local event and matched linear geometry'),
 (5,9,'joint_699_native','native_cluster','native_mixed','Selected multi-crossing geometry'),
 (5,9,'fft_cluster_endpoints','numerical_cluster','independent','Nonadditivity intrinsic to specified geometry and launch'),
 (5,9,'fft_spacing_limits','cluster_spacing','independent','Spacing and phase experiment'),
 (5,9,'route699_local_and_continuous','cluster_full','comparison','Local and end-to-end response kept separate'),
 (6,3,'directional_summary','directional','native_2026','Per-source, per-port, center plane and all-plane screen. Absolute column controls admission.'),
 (6,3,'paired_planes','directional_planes','native_2026','Poynting-basis matched measurements and sensitivity, unconditional blanks preserved'),
 (6,3,'reciprocity','reciprocity','native_2026','Complex co-polar entries. Weak-signal and source checks required.'),
 (6,3,'balances','port_budget','native_2026','A remainder may include truncation and model error. No reclassification as radiation.'),
 (6,3,'directional_gates','port_gates','comparison','Common physical planes only, per-direction model checks'),
 (6,8,'roles_ports','legacy_directional','native_2026','Legacy mode overlap, absolute XT withheld'),
 (7,4,'neff','modal_index','native_2026','Reported vector indices and finite display precision'),
 (7,4,'fem_sections','vector_section','native_2026','Local mode-block localization. Use quantization, localization and same-plane tests.'),
 (7,4,'parallel_native','parallel_native','native_2026','Continuous one-way scalar BeamPROP transfer, retain matched receiver floor'),
 (7,4,'fdtd_pairs','parallel_fdtd','native_2026','Short vector check only, no extrapolation to centimetres'),
 (7,4,'sem_scan/initial_sweep','scalar_sweep','independent','Single-mode inputs on ideal identical cores, sampled orientations, lossless model'),
 (7,4,'sem_scan/kernels','scalar_kernel','independent','Signed scalar couplings in site-local basis, units 1/um'),
 (7,4,'sem_scan/direct_local_basis','scalar_direct','independent','Symmetry corrections and numerical eigenvalue resolution'),
 (7,4,'sem_scan/thresholds','spacing_scenario','scenario','Not an engineering requirement, phase-matched worst sampled orientation'),
 (7,4,'sem_scan/mixed','mixed_fraction','scenario','Higher-mode power fraction controlled, no real-route claim'),
 (7,4,'sem_scan/phase_xy','mixed_phase','scenario','Relative phase and orientation conditional'),
 (7,4,'skew/survey/summary','angular_coupling','scenario','Local angle, finite interaction range and phase'),
 (7,4,'cross_model','coupling_comparison','comparison','Scalar, native propagator and Ey vector comparator kept distinct'),
 (8,7,'interface_complex','continuity','native_mixed','Physical input polarization and component boundaries defined in evidence'),
 (8,7,'power_segments','power_segments','native_mixed','Segment changes from continuous monitor traces'),
 (8,7,'power_step_contrast','power_deltas','comparison','Differences of internal modal power and window balance'),
 (8,11,'jobs/states28/incident','route_modal_input','independent','Modelled complex incident states in local frame'),
 (8,11,'jobs/states28/operators','modal_operators','independent','Three-mode maps, external NPZ stored in board_catalog'),
 (8,11,'jobs/structure_v1/real_structure_corrections','site_corrections','independent','Prefix, offset, local transfer and actual receiving continuation under same-direction approximation'),
 (9,5,'arc741_pairs','turn_741','native_2026','Near skew pair, full and artificial inputs are separate'),
 (9,5,'exposure_pairs','exposure','native_2026','Pure mode local test with original core orientation'),
 (9,5,'open_pair_results','open_boundary','independent','Two-guide full scalar run, no other board channels'),
 (9,5,'branch_pairs','branch_compare','native_mixed','Observed exit and measured-field branch interventions only'),
 (9,5,'branch_fft_pairs','branch_independent','independent','Separate continued open window from same incident file'),
 (9,7,'continuous_observations','whole_route','native_mixed','Isolated channel continuous propagation and separately added nominal loss'),
 (9,7,'O0_O1_O2_610','route_610','comparison','Common route id 610, separate original geometries'),
 (9,7,'prediction_errors','prediction_errors','comparison','De-embedded prediction versus native continuous observation'),
 (9,11,'jobs/targets/directed_14','target_pairs','geometry','True board hash, direction, aperture and closest station'),
 (9,11,'jobs/sem_press_compare/SEM_PRESSURE','stress_01','scenario','Fixed 1 percent odd-mode fraction; no device claim'),
 (9,11,'jobs/sem_press_compare/all_scenarios','stress_all','scenario','Linear-power aggregate, model domain and exclusions retained'),
 (9,11,'board_catalog','matrix_files','artifact_index','Raw matrices, coverage masks and route-specific provenance in the 11 folder'),
 (10,2,'power_by_case','power_flux','native_mixed','Lossless guide, DFT and native flux diagnostics'),
 (10,2,'offset_summary','stagger','native_2026','Interpolation model and raw monitor residual'),
 (10,2,'standards_results','power_standard','native_2026','Explicit input, direction and normalization standards'),
 (10,2,'yee_summary','yee_standard','native_2026','De-staggered discrete mode fit; do not convert residual into a certified reflection'),
 (10,4,'scalar_observables','scalar_checks','independent','Numerical checks within an ideal scalar model only'),
 (10,4,'section_controls','vector_checks','comparison','Separate mesh, rotation, window, precision and centroid tests'),
 (10,6,'strict_grid_review','grid_gate','comparison','Failures as well as pass conditions, per observable'),
 (10,6,'same_grid_2020_2026','version_checks','comparison','Compare identical designs only'),
 (10,6,'boundary_measurements','boundary_checks','comparison','Changes of exterior boundary and physical aperture'),
 (10,6,'O2_process_contrast','process_stress','scenario','Local parameter change applied to a component budget'),
 (10,8,'index_actual','dielectric','native_2026','Native index export versus analytical union. Yee updates not exposed.'),
 (10,0,'current_mapping_947','recovery','provenance','Original frozen keys, aliases and restart status')]
 for group,folder,file,key,tier,scope in mapping:yield key,group,P[folder]/(file+'.csv'),tier,scope
 yield from manifest(P)
 for key,f in [('board_metrics','BOARD_COMPARISON.csv'),('coverage','CROSSTALK_COVERAGE.csv')]:
  yield key,9,R/f,'comparison','Board prediction, masked coverage and status columns control interpretation'
def build():
 global catalogue,missing
 catalogue=[];missing=[]
 def export(tmp):
  if tmp.exists():raise FileExistsError(tmp)
  with sqlite3.connect(tmp) as c:
   c.execute('pragma temp_store=MEMORY')
   c.execute('pragma cache_size=-20000')
   for key,group,path,tier,scope in sources():sheet(c,key,group,path,tier,scope)
   c.execute('create table evidence(table_name text primary key,section int, section_zh text, rows int, evidence_tier text, applies_to text, origin text, sha256 text,bytes integer,absolute_board_xt_valid integer check(absolute_board_xt_valid=0))')
   c.executemany('insert into evidence values (?,?,?,?,?,?,?,?,?,?)',[list(r.values())for r in catalogue])
   # Explicit opt-in only for new values meeting the component gate. The physical validity and coverage of v3 data do not change.
   c.execute("""create view component_budget as
    with scope(m) as (values ('fund'),('guided'))
    select b.id,b.geometry_sha256,b.kind,b.length_mm,b.height_um,s.m as mode,
     case s.m when 'fund' then b.fund_db else b.guided_db end as old_db,
     case s.m when 'fund' then b.fund_status else b.guided_status end as old_status,
     v.value_db as new_candidate_db,v.status as new_status,
     case when v.eligible_for_replacement='True' and v.version like '2026%' and v.value_db is not null then v.value_db
          when s.m='fund' then b.fund_db else b.guided_db end as engineering_db,
     case when v.eligible_for_replacement='True' and v.version like '2026%' and v.value_db is not null then '2026 eligible' else 'v3 historical budget' end as selection,
     b.method as old_method,b.support as old_support,b.source as old_source,v.evidence_path as candidate_source,
     v.monitor_sha256 as candidate_sha,v.decision as decision
     from legacy_component b cross join scope s left join loss_candidate v on v.id=b.id and v.scope=s.m""")
   for name,kinds in [('planar_loss',('planar_block',)),('vertical_loss',('transition',)),('spatial_loss',('through_ramp','long_ramp','skew_turn')),('inclined_turn_loss',('through_ramp','skew_turn'))]:
    c.execute(f"create view {name} as select * from component_budget where kind in ("+','.join(repr(k) for k in kinds)+')')
   nr=c.execute("select count(*) from component_budget").fetchone()[0];lr=c.execute("select count(*) from legacy_component").fetchone()[0]
   assert nr==2*lr
   c.execute("create view directional_admitted as select * from directional where lower(absolute)='true' and role='branch' and lower(all_planes_xt_pass)='true'")
   c.execute("create view directional_relative as select * from directional where role='through' and lower(through_internal_pass)='true'")
   c.execute("create view unresolved_section as select * from vector_section where status='UNRESOLVED'")
   c.commit()
   assert c.execute('pragma integrity_check').fetchone()[0]=='ok'
   boards=c.execute('select count(*),sum(cast(ordered_off_diagonal as integer)) from coverage').fetchone()
   assert boards==(11,11523072),boards
   assert c.execute('select count(*) from target_pairs').fetchone()[0]==14
   assert c.execute('select count(*) from recovery').fetchone()[0]==947
   assert c.execute('select count(*) from directional_admitted').fetchone()[0]==0
   counts=dict(c.execute("select selection,count(*) from component_budget group by selection"))
   print('component metrics',counts)
  c.close()
 dbpath=B/'OpticalDB_v4.sqlite'
 atomic(dbpath,export)
 table(B/'evidence.csv',catalogue);table(B/'pending_sources.csv',missing,['table','path','section','reason'])
 save(B/'release.json',dict(name=B.name,mode='incremental research snapshot',published_local=datetime.datetime.now().astimezone().isoformat(timespec='seconds'),database_sha256=sha(dbpath),schema_script=sha(Path(__file__)),expanded_script=sha(D/'expanded.py'),n_tables=len(catalogue),n_rows=sum(r['rows'] for r in catalogue),unpublished_sources=len(missing),sections=GROUPS,absolute_board_valid=False,interpretation='Only use table-specific evidence and gates. NULL is not zero.'))
 print('validated',len(catalogue),len(missing),dbpath)
if __name__=='__main__':build()
