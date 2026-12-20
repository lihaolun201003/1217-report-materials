"""Small, addressable cache for the exact evidence used. No project tree scans.
A data source is hashed as it is read. The same path is read once in a build."""
from paths_xt import *
import sqlite3,csv,gzip,contextlib,functools,re
import pandas as pd
P8=EXP/'09_MULTIPLE_CROSSINGS'
V4=EXP/'10_OPTICAL_DATABASE_V4/RSoft_7um_1310nm_OpticalDB_v4.0'
HISTORY=EXP/'07_COMPLETE_ROUTE_PROPAGATION/modal_pose/history'
DBSRC=CACHE/'sources.sqlite'
SRC={
    'mode699':P8/'route699_mode_evolution.csv','event699':P8/'route699_events.csv',
    'planes':CROSS/'paired_planes.csv','quarter':CROSS/'quarter_planes.csv',
    'observed':CROSS/'observations.csv','quad_obs':CROSS/'quarter_observations.csv',
    'calib':P0/'calibration_gates.csv','quarter_delta':CROSS/'quarter_comparison.csv',
    'angle_survey':CROSS/'crossborn/survey/angles.csv','tangent':CROSS/'crossborn/survey/event_tangents.csv',
    'forecast':CROSS/'crossborn/forecast_test.csv','event_map':P8/'event_map_5098.csv.gz','route_check':P8/'route_identity_2048.csv',
    'native_shallow':P8/'receiver_screen.csv','native_control':CROSS/'S_reciprocity.csv',
    'coverage':EXP/'CROSSTALK_COVERAGE.csv','board_compare':EXP/'BOARD_COMPARISON.csv',
    'priority':J/'targets/directed_14.csv','priority_release':J/'release_01/PRIORITY_14.csv',
    'directional_arc':J/'trace_summary_02/observations.csv',
    'arc_qa':J/'trace_summary_02/grid.csv','arc_summary':J/'trace_summary_02/board.csv',
    'sem_qa':J/'sem_press_compare/SEM_PRESSURE.csv','refinement':J/'matched_four/board_differences.csv',
    'port_model':J/'continuous/continuous_routes.csv.gz',
    'structure':J/'structure_v1/real_structure_corrections.csv',
    'reverse':J/'counter_sem/wrong_terminal.csv','cluster':J/'cluster_evolve/cluster_summary.csv',
    'longitudinal':J/'counter_sem/longitudinal_controls.csv',
    'fdtd_near':COUPLE/'fdtd_pairs.csv','fem_native':COUPLE/'fem_sections.csv',
    'bpm_near':COUPLE/'parallel_native.csv','cross_method':COUPLE/'cross_model.csv',
    'radial':COUPLE/'sem_scan/radial_envelope.csv','mixed':COUPLE/'sem_scan/mixed.csv',
    'threshold':COUPLE/'sem_scan/thresholds.csv','kernels':COUPLE/'sem_scan/kernels.csv',
    'local_modes':COUPLE/'sem_scan/actual_local.csv','angle_projection':COUPLE/'skew/survey/summary.csv',
    'local_section':COUPLE/'sem_board/local_coefficients.csv','arrays':COUPLE/'array_model/simultaneous.csv',
    'poses':HISTORY/'range.csv','beam_open':REAL/'open_pair_results.csv',
    'beam_ports':REAL/'open_ports.csv','native_2020':REAL/'branch_2020_all.csv',
    'branch_window':REAL/'branch_pairs.csv','arc741':REAL/'arc741_pairs.csv',
    'short_exposure':REAL/'exposure_pairs.csv','ablation':REAL/'source_decomposition.csv',
    'cuda_open':REAL/'cuda_pairs.csv','open_methods':REAL/'branch_method_delta.csv',
    'ledger':EXP/'NATIVE_SIMULATION_LEDGER.csv','sensitivity_ctr':J/'counter_sem/reciprocity.csv','xtrace_ref':J/'trace_summary_02/contrasts.csv','sem_probes':COUPLE/'sem_scan/direct_local_basis.csv'
}
def init(conn):
    conn.execute('CREATE TABLE IF NOT EXISTS source_info (id TEXT PRIMARY KEY, path TEXT UNIQUE, sha256 TEXT, bytes INTEGER, mtime_ns INTEGER, nrows INTEGER, bools TEXT, replacements TEXT)')
def columns(tab):
    cols={};seen=set()
    for c in tab.columns:
        name=c
        while name.casefold() in seen:name+='_alt'
        seen.add(name.casefold())
        if c!=name:cols[c]=name
    return cols
def source_table(conn,key,p):
    require(re.fullmatch('[a-z0-9_]+',key),'SQL label')
    info=conn.execute('SELECT path,sha256,bytes,mtime_ns,nrows FROM source_info WHERE id=?',(key,)).fetchone()
    t=p.stat()
    if info and info[0]==rel(p) and info[2:4]==(t.st_size,t.st_mtime_ns):return
    b=p.read_bytes();h=sha(b)
    a=pd.read_csv(io.BytesIO(b),encoding='utf-8-sig',compression='gzip' if p.suffix=='.gz' else None,
        low_memory=False,float_precision='round_trip')
    require('index' not in a.columns or len(a.columns)>1,'table')
    bools=[c for c in a if a[c].dtype==bool]
    changes=columns(a)
    a.rename(columns=changes).to_sql('raw_'+key,conn,index=False,if_exists='replace',chunksize=4096)
    conn.execute('INSERT OR REPLACE INTO source_info VALUES(?,?,?,?,?,?,?,?)',(key,rel(p),h,len(b),t.st_mtime_ns,len(a),json.dumps(bools),json.dumps(changes)))
    conn.commit()
def prep():
    with sqlite3.connect(DBSRC) as conn:
        init(conn)
        for k,v in SRC.items():source_table(conn,k,v)
        for board in [v[0] for v in conn.execute('select board from raw_coverage')]:
            for k,v in [('parallel',J/f'geo_{board}/parallel.csv'),('sens',J/f'matrix_{board}/theory_sensitivity.csv'),('local',J/f'matrix_{board}/local_native.csv')]:
                source_table(conn,k+'_'+board.lower(),v)
        print('cached tables, distinct bytes',conn.execute('SELECT count(*),sum(bytes) FROM source_info').fetchone())
@functools.lru_cache(None)
def registry():
    with contextlib.closing(sqlite3.connect(DBSRC.as_uri()+'?mode=ro',uri=True)) as con:
        con.row_factory=sqlite3.Row
        return {r['id']:dict(r) for r in con.execute('select * from source_info')}
def src(t,where='',pars=()):
    t=t.lower();d=registry()[t]
    with contextlib.closing(sqlite3.connect(DBSRC.as_uri()+'?mode=ro',uri=True)) as con:
        query='select * from "raw_'+t+'"'
        if where:query+=' where '+where
        df=pd.read_sql_query(query,con,params=pars)
    df=df.rename(columns={v:k for k,v in json.loads(d['replacements']).items()})
    for c in json.loads(d['bools']):df[c]=df[c].astype(bool)
    return df
def pack(con,name,t):
    t=t if isinstance(t,pd.DataFrame) else pd.DataFrame(t)
    if not len(t.columns):raise ValueError('specify columns for empty '+name)
    require(not columns(t),'column collision '+name+str(columns(t)))
    for c in t.select_dtypes(include=['float']):
        require(not np.isinf(t[c].values).any(),name+'.'+c)
    # Ensure that wholly missing numeric outputs remain nullable numerics, not
    # placeholders, text sentinels or zeros.
    types={c:'REAL' for c in t.columns if t[c].isna().all() and (c.lower().endswith(('_db','_ratio','_power')) or c in ['pout','pin'])}
    t.to_sql(name,con,if_exists='replace',index=False,chunksize=2048,dtype=types or None)
def source_rows(book):
    return [dict(path=p,**s) for p,s in sorted(book.items())]
def matrix(f,rows,expected=None):
    return np.load(io.BytesIO(tracked(f,rows,expected)),allow_pickle=False)
def export_csv(f,rows):
    if isinstance(rows,pd.DataFrame):df=rows
    else:df=pd.DataFrame(rows)
    atomic(f,df.to_csv(index=False,float_format='%.11g',lineterminator='\r\n',na_rep='').encode('utf-8-sig'))
if __name__=='__main__':prep()
