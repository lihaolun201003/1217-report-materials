"""Independent checks of numeric masks, directions, CSV, vector figures, PDF
readability and source linkage. All QA artefacts are outside the delivery tree."""
from results import *
import gates,hashlib,shutil,subprocess,math,struct
from summary_csv import rows
def close(x,y,why,tol=1.e-8):
    if pd.isna(x) and pd.isna(y):return
    require(pd.notna(x) and pd.notna(y) and abs(float(x)-float(y))<tol,why+' '+str((x,y)))
def exercise_terminals():
    # Test the real solver-specific requirements away from all measured rows.
    base=dict(board='SYNTHETIC',source=1,receiver=3,terminals='IN_TO_OUT',all_interactions=True,
         direction_verified=True,calibration_pass=True,launch_valid=True,flux_closed=True,matched_blank=True,
         pin=2.,pout=2.e-4,min_margin_db=10.,n_planes=3,plane_db=.7,grid_db=.6,receiver_verified=True,
         boundary_db=.8,reference_db=.004,fit_db=.3,identity_verified=True,native_log=True)
    for solver,layer,options in [('FullWAVE','native',dict(time_db=.2,precision_pass=True,coordinate_db=.3,reciprocity_db=.4)),
                    ('BeamPROP','native',dict(phase_history_verified=True,angular_range_verified=True)),
                    ('SEM','model',dict(model_validated=True))]:
        record=dict(base,solver=solver,layer=layer,**options)
        P,V=gates.accept_pairs([record],record['board'],layer,3)
        require(P[0,2]==.0001 and V[0,2] and not V[2,0] and V.sum()==1,'valid dynamic '+solver)
        for name in list(options)+['min_margin_db','grid_db','matched_blank','all_interactions','calibration_pass']:
            missing=record.copy();del missing[name]
            require(gates.certify_port(missing)[0] is None,'reject missing '+name)
def check_db(d,preview=False):
    gates.tests();exercise_terminals()
    require(d.q('PRAGMA integrity_check').iloc[0,0]=='ok','SQL integrity')
    if not preview:require(d.meta().stage=='release','preview is not a release')
    for name in ['native_receipts','board_manifest','source_info','file_receipts']:
        require(len(d.t(name))>0,name)
    tasks=d.t('native_receipts')
    require((tasks.state=='COMPLETED').all() and (tasks.rc==0).all() and
            (tasks.loc[tasks.solver=='FullWAVE','gpu_verified']==1).all(),'solver logs')
    book=d.t('file_receipts').set_index('path')
    require((book.sha256.str.len()==64).all() and (book.bytes>=0).all(),'identified files')
    for q in tasks.itertuples():
        require(book.at[q.receipt,'sha256']==q.receipt_sha,'native task hash')
        for k in (q.inputs,q.outputs):
            for n,h in json.loads(k).items():
                p=q.receipt.rsplit('/',1)[0]+'/'+n
                require(book.at[p,'sha256']==h,'solver file identity '+p)
    # Positive gates, with dynamic eligibility. There is no constraint on
    # the number of approved records.
    claims=d.t('evidence_candidates')
    for k in ['all_interactions','direction_verified','calibration_pass','launch_valid','flux_closed','receiver_verified',
        'matched_blank','identity_verified','model_validated','native_log','precision_pass','phase_history_verified','angular_range_verified']:
        if k in claims:claims=claims.assign(**{k:claims[k].fillna(0).astype(bool)})
    for c in claims.to_dict('records'):
        x,why=gates.certify_port(c)
        require((not why)==bool(c['accepted']) and why==c['reasons'],'terminal gate replay '+c['origin'])
        close(x,c['absolute_ratio'],'terminal ratio')
    crossings=d.t('cross_results')
    for k in ['launch_ok','coarse_local','calibrated','absolute_projection_evidence','energy_closed']:
        crossings=crossings.assign(**{k:pd.to_numeric(crossings[k]).fillna(0).astype(bool)})
    for r in crossings.to_dict('records'):
        v=gates.directional(r)
        require(bool(r['qualified'])==v['qualified'] and bool(r['grid_pass'])==v['grid_pass'] and r['reasons']==v['reasons'],'cross gating '+r['key'])
        close(r['absolute_xt_db'],v['absolute_xt_db'],'approved value')
    u=d.t('cross_observations')
    require((u.groupby(['key','port','mode','aperture']).size()==3).all(),'triplet')
    require(np.max(abs(dba(u.output/u.incident)-u.xt_db.to_numpy()))<1.e-8,'normalization')
    floor=np.maximum(np.maximum(lin(u.blank_db),(np.sqrt(u.power)-np.sqrt(lin(u.qr_db)))**2),1.e-30)
    require(np.max(abs(dba(floor)-u.floor_db))<2.e-6,'noise')
    s=d.t('near_spacing');require(s.formula_check_db.max()<1.e-7 and (s.model_pass==(s.pred_db<=s.target_db)).all(),'spacing')
    require((d.t('near_routes',"sense='counter'").counter_terminal=='IN_TO_IN').all(),'counter')
    e=d.t('g4_event_terms');require((e.original_branch==np.where(e.alignment==1,'P3','P4')).all(),'branch routing')
    require(len(e)==2566 and e.event.nunique()==1283,'G4 layout')
    if not preview:
        require({'G4_542_F','G4_568_F','G4_586_F','178_mesh','741_Z1778_pre','741_O2_pre'}.issubset(set(d.t('near_beam_pairs').label)),'targeted controls')
        require(len(d.t('cross_experiments',"origin='new'"))==len(tasks[tasks.solver=='FullWAVE']),'all activated controls paired')
    return {'tables':int(d.q("SELECT count(*) n FROM sqlite_master WHERE type='table'").n.iloc[0]),'receipts':len(tasks),'files':len(book),'gate_checks':len(crossings)+len(claims)}
def manual_quantile(x,q):
    n=len(x);p=(n-1)*q;lo=math.floor(p);hi=math.ceil(p)
    return x[lo]+(x[hi]-x[lo])*(p-lo)
def check_matrices(d):
    specs=d.t('board_masks');summary=d.t('board_summary')
    units=d.t('board_manifest')
    require(len(units)==11 and set(units.board)==set(summary.board),'boards')
    approved=d.t('approved_terminals')
    tot=0;errors=[]
    for b in units.itertuples():
        f=DBDIR/b.matrix;data=f.read_bytes()
        require(sha(data)==b.sha256 and len(data)==b.bytes,'matrix digest '+b.board)
        with np.load(io.BytesIO(data),allow_pickle=False) as z:
            A=dict(z.items())
        require(str(A['geometry_sha256'].item())==b.layout_sha256 and np.array_equal(A['route_ids'],np.arange(1,1025)),'axes')
        require(np.allclose(.99*A['sem_fund_power']+.01*A['sem_odd_power'],A['sem_1pct_power'],rtol=1e-12,atol=0,equal_nan=True),'stress mixture')
        for tier in ('native','model'):
            M=A[tier+'_absolute_valid'];Q=A[tier+'_absolute_power']
            require(np.array_equal(M,np.isfinite(Q)),'unknown mapping')
            records=approved[(approved.board==b.board)&(approved.layer==tier)]
            require(len(records)==M.sum(),'evidence to mask')
            for r in records.itertuples():
                require(abs(Q[int(r.source)-1,int(r.receiver)-1]/r.absolute_ratio-1)<1e-10,'evidence to power')
        if b.board=='G4':
            require(np.array_equal(A['combined_mask'],A['sem_mask']|A['cross_scenario_mask']) and not (A['sem_mask']&A['cross_scenario_mask']).any(),'distinct supports')
            events=d.t('g4_event_terms')
            for (i,j),w in events.groupby(['source','receiver']):
                if w.scenario_ok.all():
                    require(abs(math.fsum(w.p_local)/A['cross_power'][i-1,j-1]-1.)<1e-10,'ordered crossing sum')
        for r in specs[specs.board==b.board].itertuples():
            g=summary[(summary.board==b.board)&(summary.method==r.method)].iloc[0]
            p=A[r.power];m=A[r.valid_for_scope]
            require(p.shape==m.shape==(1024,1024) and m.dtype==bool and not m.diagonal().any(),'mask '+b.board)
            count=m.sum(0);ok=count>0
            require(m.sum()==g.covered_pairs and ok.sum()==g.covered_receivers and np.all(np.isfinite(p[m])) and (p[m]>=0).all(),'eligible')
            tot+=1
            if (r.whole_required and not np.all(count==1023)) or not m.any():
                require(g[['max_pair_db','max_rx_db','mean_db','p95_db','p99_db']].isna().all(),'incomplete coverage')
                continue
            # Independent transposed receiver reduction. No fill of absent target columns.
            val=np.where(m.T,p.T,0.).copy(order='C')
            sums=np.sum(val,axis=1)
            x=np.sort(sums[ok]);k=int(g.source)-1;j=int(g.receiver)-1
            require(m[k,j] and p[k,j]==np.max(val),'strongest pair lookup')
            require(abs(sums[int(g.max_rx_id)-1]/x[-1]-1)<1.e-10,'peak receiver')
            numbers={'max_pair_db':db(np.max(val)),'max_rx_db':db(x[-1]),'mean_db':db(math.fsum(x)/len(x)),
                     'p95_db':db(manual_quantile(x,.95)),'p99_db':db(manual_quantile(x,.99))}
            for key,v in numbers.items():
                close(v,g[key],b.board+' '+r.method+' '+key)
                errors.append(abs(g[key]-v))
    return dict(boards=len(units),method_masks=tot,checked_numbers=len(errors),largest_difference_db=max(errors))
def check_csv(d,preview):
    f=CACHE/'preview.csv' if preview else SUMMARY
    t=pd.read_csv(f,encoding='utf-8-sig',keep_default_na=False,na_values=[''])
    v=rows(d)
    require(len(v)==len(t) and list(v.columns)==list(t.columns),'CSV columns and rows')
    for key in v:
        if pd.api.types.is_numeric_dtype(v[key]):
            require(np.allclose(pd.to_numeric(v[key]).to_numpy(dtype=float,na_value=np.nan),pd.to_numeric(t[key]).to_numpy(dtype=float,na_value=np.nan),
                rtol=5e-10,atol=1.e-10,equal_nan=True),'numeric column '+key)
        else:
            require((t[key].fillna('').astype(str)==v[key].fillna('').astype(str)).all(),'CSV text '+key)
    require(t.loc[t.有效性=='未知','数值'].isna().all(),'CSV unknown')
    return dict(csv_rows=len(t),unknown_rows=int(t.数值.isna().sum()))
def check_pdf(d,preview=False,render=True):
    sys.path.insert(0,str(WORK/'deps'))
    import pymupdf as pdf
    from figures import NAMES
    from pypdf import PdfReader
    f=CACHE/'preview_report.pdf' if preview else REPORT
    out=CACHE/('proof_preview' if preview else 'proof_final')
    out.mkdir(exist_ok=True)
    figures=CACHE/'preview_figures' if preview else FIG
    num=0;parts=[]
    for fn in [f]+[figures/(name+'.pdf') for name in NAMES]:
        v=pdf.open(fn)
        require(v.is_pdf and not v.needs_pass,'open PDF')
        if fn==f:require(len(v)==13 and len(v.get_toc())==len(v),'chapter map')
        else:require(len(v)==1,'figure count')
        pulled=[]
        for j,page in enumerate(v):
            tx=page.get_text();pulled.append(tx)
            require('\ufffd' not in tx and '\x00' not in tx and len(tx)>65,'text extraction '+fn.name)
            for bb in page.get_text('blocks'):
                require(bb[0]>-1.5 and bb[1]>-1.5 and bb[2]<page.rect.width+1.5 and bb[3]<page.rect.height+1.5,'text clipping '+fn.name+' '+str(bb[:4]))
            if render and fn!=f:page.get_pixmap(matrix=pdf.Matrix(1.6,1.6)).save(out/(fn.stem+'.png'))
            num+=1
        if fn==f:
            parts=pulled
            require(len(PdfReader(fn).pages)==len(v),'PDF independent parser')
        else:
            number=NAMES.index(fn.stem)
            norm=lambda s:''.join(s.split())
            require(norm(pulled[0][:22]) in norm(parts[[3,4,5,8,9,11,12][number]-1]),'figure in report '+fn.name)
        v.close()
    for k in FOCUS:
        s=d.board(k)
        for x in ['max_pair_db','max_rx_db','mean_db','p95_db','p99_db']:
            require(dbn(s[x]) in parts[0],'first page '+k+' '+x)
    require('绝对' in parts[0] and '条件' in parts[0] and '校准' in parts[9],'status text')
    if render:
        if shutil.which('pdftoppm'):
            subprocess.run(['pdftoppm','-scale-to','1190','-png',str(f),str(out/'page')],check=True,creationflags=getattr(subprocess,'CREATE_NO_WINDOW',0),
              stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=180)
        else:
            with pdf.open(f) as v:
                for j,page in enumerate(v):page.get_pixmap(matrix=pdf.Matrix(1.41,1.41)).save(out/f'page-{j+1:02d}.png')
        require(all((out/f'page-{i:02d}.png').stat().st_size>25000 for i in range(1,14)),'page renders')
    return dict(pdf_pages=len(parts),figure_files=len(NAMES),text_characters=sum(map(len,parts)),report_sha256=sha(f.read_bytes()))
def run(d,preview=False,render=True):
    summary={}
    for fn in (check_db,check_matrices,check_csv,check_pdf):
        if fn==check_matrices:r=fn(d)
        elif fn==check_pdf:r=fn(d,preview,render)
        else:r=fn(d,preview)
        print(fn.__name__,r,flush=True);summary.update(r)
    save(CACHE/('draft_checks.json' if preview else 'release_checks.json'),summary)
    return summary
if __name__=='__main__':run(*arguments(),render='--no-render' not in sys.argv)
