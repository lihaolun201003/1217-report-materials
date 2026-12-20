"""Build an independent, auditable SQLite release. Does not call the historical
publisher or inherit its certification decisions. Raw extracts live in raw_*.
NPZ paths are relative to the directory that contains XT_1024.sqlite."""
from sources import *
import board,crossing,proximity,insights,gates,native
import datetime,platform
TEMPDB=CACHE/'development.sqlite'
INFO=[
 ('cross_results','每行是一个工况、侧臂与接收模态组合。center_db 是实读值，grid_pass 需相邻两档同时合格。只用 qualified 选取绝对值。'),
 ('cross_observations','FullWAVE 成对读数。固定同一端口、同一切面和半孔径，不同孔径不能当作重复测量。'),
 ('cross_field_cuts','重读的 DFT 六分量复场经旋转和正反向分解后的各截面数据。复数用最后一维 [实部, 虚部] 表示。'),
 ('near_observations','原生读数按本地检验分类。查 interpretation 了解适用范围。局部筛选不代表端到端有效。'),
 ('near_routes','真实邻近结构及方向。co_db 配合 co_checked_mask。trace_s_db 和 trace_r_db 配合 trace_joint_mask。'),
 ('near_spacing','50 µm 无失谐、等芯、单对的条件计算。最大长度为空时查 length_limit_exceeds_range。'),
 ('g4_event_terms','真实物理交叉按两个方向登记。P3 与 P4 由受端方向选择。p_local 只给局部单位入射量。'),
 ('board_summary','有向矩阵各证据层汇总。以方法名关联 board_masks。complete 是该层覆盖，不等于物理验收。'),
 ('board_receivers','有贡献且有资格汇总的接收端。sum_power 为不同单位源之间的非相干功率和。'),
 ('board_comparison','每列按第二个方案减第一个方案计算。same_directed_support 指两者使用相同编号对。'),
 ('board_manifest','每板 NPZ 含 1024×1024 的线性功率和掩码。第 0 维为源，第 1 维为受端。编号等于下标加 1。'),
 ('board_masks','power 是功率数组名，valid_for_scope 是与之配套的布尔数组名。未筛选的估计不能填补已筛选的缺口。'),
 ('evidence_candidates','逐项验收。未通过原因以竖线分隔。单独审查方向、归一化、边界、全链路与数值底噪。'),
 ('raw_*','保留原始观测、几何、模式数据与历史对照。历史发布标记不参与本版本绝对值的放行。'),
 ('source_info','原文件指纹。原列名若只含大小写差异，replacements 指定 SQLite 一一对应的替代名。'),
 ('file_receipts','输入与计算过程的相对路径、大小、SHA-256。前缀含义见代码 paths_xt.py。'),
 ('native_receipts','本轮新增的求解任务及凭据。指纹指向对应 task.json，输入与输出的原始指纹保存为 JSON。'),
 ('board_numeric_audit','独立从线性功率回算历史汇总的逐板误差。对照仅用于检查读数，不能作为物理校准。'),
 ('check_g4_history','699 的既有模式演化结合交叉 542 的局部读数。被动算子不等式仅用于入射模态不确定性。'),
 ('check_o2_changes','相同接收端的 O2 与 O0 对照。另给两者共同排除反向平行段的结果。'),
]
def stage_tables(conn,path):
    with contextlib.closing(sqlite3.connect(path.as_uri()+'?mode=ro',uri=True)) as src0:
        tabs=[t[0] for t in src0.execute("select name from sqlite_master where type='table' order by name")]
    conn.execute('ATTACH DATABASE ? AS imported',(path.as_uri()+'?mode=ro',))
    for n in tabs:
        require(re.fullmatch(r'[A-Za-z0-9_]+',n),'SQL name')
        if n=='raw_ledger':
            conn.execute('CREATE TABLE raw_ledger AS SELECT * FROM imported.raw_ledger WHERE substr(section,1,2) in ("02","03","04","05","08","09","11")')
        elif n=='raw_board_compare':
            conn.execute('CREATE TABLE raw_board_compare AS SELECT board,alias,routes,lifts,same_plane_crossings,v3_fund_mean_db,v3_fund_max_db FROM imported.raw_board_compare')
        elif n=='raw_port_model':
            conn.execute('CREATE TABLE raw_port_model AS SELECT board,scope,route_id,route_hash,v3_route_hash,length_mm,h28w_odd_guided_fraction,h24w_odd_guided_fraction FROM imported.raw_port_model')
        else:conn.execute(f'CREATE TABLE "{n}" AS SELECT * FROM imported."{n}"')
    conn.commit();conn.execute('DETACH DATABASE imported')
def native_receipts(book,full):
    import cpu_checks,hotspots
    names=[name+'_'+s for name,*_ in native.PLAN for s in ('off','on')]
    cpu=[k+'_'+s for k in cpu_checks.LABELS for s in (['on'] if k=='367_window' else ['on','off'])]
    cpu+=[f'G4_{ev}_F_{s}' for ev,_,_ in hotspots.choose() for s in ['on','off']]
    out=[]
    for name in names+cpu:
        t=(NATIVE if name in names else NATIVE/'cpu')/name/'task.json'
        if not t.exists() and not full:continue
        r=json.loads(tracked(t,book))
        if not full and r.get('state')!='COMPLETED':continue
        require(r['state']=='COMPLETED' and r['rc']==0 and not r['missing'],'native completion '+name)
        if name in names:require(r['gpu'],'GPU log for '+name)
        prev=r.get('prev',{})
        for k,v in prev.items():
            if isinstance(v,dict) and 'sha256' in v:book[k]=v
        for side in ('inputs','outputs'):
            for f,dig in r[side].items():
                q=t.parent/f;ref=rel(q)
                if ref in book:
                    require(book[ref]['sha256']==dig,'receipt input or output mismatch')
                else:
                    # Hash unparsed small files, never reload wave arrays already read by a solver parser.
                    tracked(q,book,dig)
        out.append(dict(case_id=name,solver=r['solver'],state=r['state'],started=r['start'],ended=r['end'],rc=r['rc'],
            gpu_verified=r.get('gpu'),inputs=json.dumps(r['inputs'],sort_keys=True),outputs=json.dumps(r['outputs'],sort_keys=True),
            argv=json.dumps(r['argv'],ensure_ascii=False),receipt=rel(t),receipt_sha=book[rel(t)]['sha256']))
    return out
def unsuccessful(book):
    rows=[]
    root=NATIVE/'cpu/367_window_on_stopped_omp'
    if (root/'resource_stop.json').is_file():
        j=json.loads(tracked(root/'task.json',book));s=json.loads(tracked(root/'resource_stop.json',book))
        tracked(root/'console.log',book);tracked(root/'log.txt',book)
        for n,h in j['inputs'].items():tracked(root/n,book,h)
        fresh=NATIVE/'cpu/367_window_on/task.json'
        if fresh.is_file():require(obj(fresh)['inputs']==j['inputs'],'FemSIM retry inputs must match')
        rows.append(dict(attempt=root.name,solver=j['solver'],status=j['state'],rc=j['rc'],accepted=False,
                        reason=s['reason'],retry='367_window_on',receipt=rel(root/'task.json')))
    return pd.DataFrame(rows,columns=['attempt','solver','status','rc','accepted','reason','retry','receipt'])
def mkbook(*items):
    book={k['path']:{f:k[f] for f in ['sha256','bytes','mtime_ns']} for k in registry().values()}
    for batch in items:
        for k in batch:
            v=k['path']
            if v in book:require(book[v]['sha256']==k['sha256'],'conflicting file '+v)
            book[v]={t:k[t] for t in ('sha256','bytes','mtime_ns')}
    return book
def index(c):
    idx=[('board_summary','board,method'),('board_masks','board,method'),('board_manifest','board'),
         ('board_receivers','board,method,receiver'),('board_comparison','first,second,method'),('board_hotspots','board,method,pair_rank'),
         ('g4_event_terms','event,source,receiver'),('cross_results','key,port,mode'),('cross_observations','key,port,mode,aperture,ordinal'),
         ('near_routes','board,source,receiver'),('near_native_fields','label,live'),('near_beam_pairs','label'),
         ('near_spacing','length_mm,odd_fraction,target_db'),('check_o2_changes','receiver'),('source_info','id'),
         ('file_receipts','path'),('native_receipts','case_id')]
    for n,key in idx:c.execute(f'CREATE UNIQUE INDEX ux_{n} ON {n}({key})')
    c.executescript("""
    CREATE INDEX ix_candidate ON evidence_candidates(board,source,receiver,layer);
    CREATE INDEX ix_trace ON raw_directional_arc(board,source,receiver,chart);
    CREATE INDEX ix_sections ON raw_structure(board,source,receiver,level);
    CREATE INDEX ix_hots ON g4_event_terms(receiver,source);
    CREATE VIEW approved_terminals AS SELECT board,source,receiver,layer,absolute_ratio,origin
       FROM evidence_candidates WHERE accepted=1 AND absolute_ratio IS NOT NULL;
    CREATE VIEW approved_crossings AS SELECT key,src,port,angle,h,mode,absolute_xt_db
       FROM cross_results WHERE qualified=1 AND absolute_xt_db IS NOT NULL;
    CREATE VIEW principal_boards AS SELECT * FROM board_summary WHERE board IN ('G4','Z2177','Z1778','O2');
    CREATE VIEW primary_crossings AS SELECT * FROM cross_results WHERE selected=1;
    CREATE VIEW terminal_gaps AS SELECT board,layer,terminals,reasons,count(*) AS n FROM evidence_candidates
        WHERE accepted=0 GROUP BY board,layer,terminals,reasons;
    """)
def build(full=True,rebuild_board=True):
    gates.tests()
    from attachments import terminals
    new_files={};additional=terminals(new_files)
    if rebuild_board or not board.STAGE.exists():
        bp,_,_,_=proximity.nativeread(full)
        board.build(bp,additional)
    a=crossing.build(full);b=proximity.build(full);h=insights.examine(a,b)
    refs=mkbook(a.pop('cross_files'),b.pop('near_files'),h.pop('check_files'),board.readstage('board_files').to_dict('records'))
    refs.update(new_files)
    tasks=native_receipts(refs,full);failed=unsuccessful(refs)
    for f in ['additional_evidence.json','crossing_controls.json']:
        if (WORK/f).is_file():tracked(WORK/f,refs)
    require(quick_check(refs),'changed evidence between processing stages')
    # Keep a portable matrix dictionary and source lineage inside the update.
    programs=[dict(file=p.name,bytes=p.stat().st_size,sha256=sha(p.read_bytes())) for p in sorted(CODE.iterdir()) if p.suffix in ['.py','.txt','.md']]
    extra=dict(program_versions=programs,native_receipts=tasks,native_failed_attempts=failed,file_receipts=source_rows(refs),dictionary=[dict(object=t,definition=v) for t,v in INFO])
    metadata=dict(project='XT_1024',version='2026.12.19.1',created=datetime.datetime.now().astimezone().isoformat(timespec='seconds'),
         board_axis0='source',board_axis1='receiver',indexing='1..1024',p_unit='ratio to one launch',db_unit='10 log10(P)',
         quantile='linear interpolation in power',unknown='NULL or NaN, consult mask',wavelength_um=1.31,core_um=7.,
         n_clad=1.5,n_core=1.5065,coherent_aggregation=False,stage='release' if full else 'preview',
         python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__)
    target=DB if full else TEMPDB
    scratch=target.with_suffix('.building')
    if scratch.exists():scratch.unlink()
    with contextlib.closing(sqlite3.connect(scratch,uri=True)) as c:
        c.execute('PRAGMA user_version=501');c.execute('PRAGMA synchronous=NORMAL')
        stage_tables(c,DBSRC);stage_tables(c,board.STAGE)
        for name,v in dict(**a,**b,**h,**extra,release_info=[metadata]).items():pack(c,name,v)
        index(c);c.commit()
        require(c.execute('PRAGMA quick_check').fetchone()[0]=='ok','SQLite')
        n=c.execute('select count(*) from sqlite_master where type="table"').fetchone()[0]
    scratch.replace(target)
    print(target.name,n,'tables',len(refs),'identified inputs',len(tasks),'new native receipts')
    return target
if __name__=='__main__':
    build('--preview' not in sys.argv,'--reuse-board' not in sys.argv)
