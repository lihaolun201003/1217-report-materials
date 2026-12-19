"""Read the ten requested project roots, track explicit plans and limitations, and preserve pointers to original records."""
from audit_common import *
import ast
ROOTS={**{'Phase'+str(i):q for i,q in PHASES.items()},'FINAL':F,'CROSSING':C,'SPATIAL':S,
    'ZERO':EX/'ZERO_CROSSING_1024','INCLINED':EX/'INCLINED_TURNS_1024'}
SKIP={'__pycache__','.git','node_modules','.pytest_cache','.venv','native','native_local','_p1_generated','_p3_native','raw_fields','figures','rendered','images','__MACOSX'}
FLAGS={'unstarted':r'未启动|未执行|未计算|未运行|未开展|已取消|取消的|停止点|未完成|部分完成|暂停|中止|挂起|冻结任务|unrun|cancelled|not_[a-z]*started|unlaunched|unattempted|unfinished|not yet (run|launched)|pending',
   'science':r'未通过|未获|未收敛|未分辨|不收敛|未认证|未校准|未标定|未验证|不合格|部分通过|未确认|未达标|不可分辨|不适用|unvalidated|unresolved|unconverged|unverified|failed.?(quality|gate)|failed.?screen|rejected|blocked|limited coverage',
   'gap':r'仍需|仍缺|需要补|后续补|未补|尚缺|尚未|缺失|缺少|待补|待验证|待校准|未覆盖|下一步|待研究|建议(测试|复算|增加|补|做)|未解决|未闭合|无法闭合|未实现|未来工作|剩余工作|future work|\bTODO\b|missing_(native|job|result)|deferred|conditional.?validation',
   'plan':r'^((async )?def (plan|tasks|prepare|run_|designs|work\(|queue|make_|protocol|submit|schedule|build_jobs|recover|check_|validate|execute)|\s*(PLAN|TASKS|CASES|ORDERS|CANDIDATES|JOBS|NATIVE|CHECK|STAGES|LEVELS|CONFIGS|TARGETS|PRIORITY|REQUIRED|SWEEP|ANGLES)\s*=)'}
FLAGS={k:re.compile(v,re.I) for k,v in FLAGS.items()}
def keepfile(name):
    return Path(name).suffix.lower() in ('.md','.py','.ps1','.m','.cpp','.sh','.bat','.cmd','.rst')
def tree(tag,p):
    for folder,children,names in os.walk(p):
        children[:]=[d for d in children if d not in SKIP and not d.startswith(('attempt-','run-20','snapshot-'))]
        for name in names:
            if keepfile(name):yield Path(folder)/name
def desc(p,root):
    extension=p.suffix.lower()
    b=p.read_bytes();s=b.decode('utf-8-sig',errors='replace')
    role='report' if extension in ('.md','.rst') else 'code'
    info=dict(file=str(p),relative=p.relative_to(root).as_posix(),type=role,bytes=len(b),sha256=sha(b),lines=len(s.splitlines()),decode_replacements=s.count('\ufffd'))
    if extension=='.py':
        try:
            t=ast.parse(s)
            defs=[k for k in ast.walk(t) if isinstance(k,(ast.FunctionDef,ast.AsyncFunctionDef))]
            info.update(function_count=len(defs),plan_functions=[k.name for k in defs if re.search(r'plan|queue|task|job|sweep|protocol|design|schedule|candidate|launch|submit|dispatch|batch',k.name,re.I)])
        except SyntaxError as e:info['parse_issue']=str(e)
    return s,info
def source_files():
    files=[];evidence=[];fail=[]
    for tag,p in ROOTS.items():
        assert p.is_dir(),p
        for f in tree(tag,p):
            try:s,info=desc(f,p)
            except OSError as error:
                fail.append(dict(project=tag,file=str(f),error=str(error)));continue
            info['project']=tag
            n=0
            for i,l in enumerate(s.splitlines(),1):
                if not l.strip() or len(l)>4096:continue
                tags=[k for k,r in FLAGS.items() if r.search(l)]
                if tags:
                    n+=1
                    evidence.append(dict(project=tag,source=info['relative'],line=i,kind=info['type'],labels=tags,text=l.strip()[:900],input_hash=info['sha256']))
            info['matching_lines']=n
            files.append(info)
        print(tag,sum(x['project']==tag for x in files),'files',len(evidence),'cumulative line hits',flush=True)
    cwrite('source/document_and_code.csv',files);cwrite('source/plan_and_limitation_lines.csv.gz',evidence)
    cwrite('source/read_exceptions.csv',fail,fields=['project','file','error'])
    return dict(examined_files=len(files),by_project=Counter(x['project'] for x in files),types=Counter(x['type'] for x in files),matching_lines=len(evidence),read_errors=len(fail),
      skipped_generated_subtrees=sorted(SKIP),note='Line-level indexing locates report statements and script plan constructors. These are review leads, not a count of optical jobs. Native and binary data were independently handled by the archive and receipt audits.')
def parameters():
    sources=[('wavelength_nm',1310,'nm',P/'MASTER_RESEARCH_REPORT.md',5,'Nominal vacuum wavelength'),
     ('cross_section',[7,7],'um',P/'MASTER_RESEARCH_REPORT.md',5,'Square step-index core'),
     ('core_index',1.5065,'1',P/'MASTER_RESEARCH_REPORT.md',5,'Nominal single-wavelength real index'),
     ('cladding_index',1.5000,'1',P/'MASTER_RESEARCH_REPORT.md',5,'Nominal single-wavelength real index'),
     ('min_design_radius',15.,'mm',P/'MASTER_RESEARCH_REPORT.md',5,'Physical design, not a convergence test'),
     ('nominal_height_pitch',50.,'um',P/'MASTER_RESEARCH_REPORT.md',5,'Nominal design pitch'),
     ('occupied_width',50.,'um',P/'MASTER_RESEARCH_REPORT.md',5,'Layout width, distinct from optical core width'),
     ('material_loss',.05,'dB/cm',P/'MASTER_RESEARCH_REPORT.md',5,'Equivalent to 0.005 dB/mm. Keep separate from geometrical excess.'),
     ('nominal_board',[150,150,1],'mm',EX/'ZERO_CROSSING_1024/README.md',58,'Historical geometric design definition'),
     ('coplanar_flat_centerline_min',80.,'um',EX/'ZERO_CROSSING_1024/README.md',58,'Original verification rule, applicable to a specific pair class'),
     ('other_spatial_min',50.,'um',EX/'ZERO_CROSSING_1024/README.md',58,'Historical other-route physical clearance'),
     ('channel_count',1024,'1',EX/'ZERO_CROSSING_1024/result/validation.json','routes','Number of routed links'),
     ('port_poses',2048,'1',EX/'ZERO_CROSSING_1024/result/validation.json','port_poses','Paired launch and receiver poses'),
     ('distinct_levels',20,'1',EX/'ZERO_CROSSING_1024/result/validation.json','distinct_levels','Number of distinct platform heights'),
     ('Z1778_same_plane_crossings',0,'1',EX/'ZERO_CROSSING_1024/result/validation.json','same_plane_crossings','Geometric crossing count only. No optical isolation inference.'),
     ('Z2177_lifts',2177,'1',EX/'INCLINED_TURNS_1024/direct_8204/audit.json','lifts','Matched inclined-turn board'),
     ('legacy_release','RSoft 2020.03','',P/'MASTER_RESEARCH_REPORT.md',5,'Historical CPU solver, not the active release.')]
    fields=[]
    for k,v,u,p,loc,comment in sources:
        if p.suffix=='.json':
            text=jread(p)[loc];assert text==v,(k,v,text)
        else:text=p.read_text(encoding='utf-8-sig').splitlines()[loc-1]
        fields.append(dict(parameter=k,value=v,unit=u,origin=str(p),sha256=sha(p),line_or_key=loc,restriction=comment,source_excerpt=text))
    cwrite('source/parameter_sources.csv',fields)
    z=EX/'ZERO_CROSSING_1024/result'
    assert sha(z/'routes_ramp.json')==jread(z/'validation.json')['board_sha256']
    u=EX/'INCLINED_TURNS_1024/direct_8204'
    raw=[]
    for tag,v in [('Z1778',z/'validation.json'),('Z2177',u/'audit.json')]:
        proof=jread(v)
        assert proof['routes']==1024 and proof['port_poses']==2048 and proof['experimental_geometry_pass']
        assert proof['same_plane_crossings']==0
        raw.append(dict(tag=tag,evidence=str(v),sha256=sha(v),**{k:proof[k] for k in ['routes','port_poses','distinct_levels','same_plane_crossings','min_3d_radius_mm','g3_compatible','optical_loss_evaluated','clearance']}))
    cwrite('source/original_geometry_checks.csv',raw)
    return len(fields)
def project_status():
    x=cread(C/'EXPERIMENT_STATUS.csv')
    known={'P0':'08_CROSSING_ANGLE_RESEARCH','P1':'08_CROSSING_ANGLE_RESEARCH','P2':'08_CROSSING_ANGLE_RESEARCH',
        'P3':'08_CROSSING_ANGLE_RESEARCH/reconstructed/P3_cases.csv','P4':'08_CROSSING_ANGLE_RESEARCH/reconstructed/P4_conditions_133.csv',
        'P5':'03_DIRECTIONAL_CROSSTALK','P6':'10_OPTICAL_DATABASE_V4'}
    typed=[]
    for n,r in enumerate(x,2):
        status=r['closeout_status'];phase=r['phase']
        if status in ('retained_verified','accepted_matched','observed_paired_native','strict_reuse'):action='REVIEW_MEASUREMENTS'
        elif status=='superseded_unlaunched':action='SUPPRESSED_BY_REVISION'
        elif status in ('rejected_incident_overlap','native_complete_joint_screen_failed'):action='FAILED_PHYSICS_GATE'
        elif status in ('closed_unrun','cancelled_scope','routine_cancelled_at_closeout','cancelled_no_dispatch','recommendation_only','optional_future_unverified_not_run_this_round'):action='RECONCILE_EXPLICIT_CANDIDATE'
        else:action='REVIEW_SCOPE_OR_HYPOTHESIS'
        typed.append(dict(row=n,**r,action=action,follow_up=known[phase]))
    assert len(typed)==1210
    cwrite('source/crossing_status_1210.csv',typed)
    ph=cread(P/'EXPERIMENT_STATUS.csv')
    ledger=cread(P/'OPTICAL_EVIDENCE_LEDGER.csv')
    assert len(ledger)==162 and len(ph)==17 and {r['stage'] for r in ph}=={r['stage'] for r in ledger}
    for r in ledger:
        src=P/r['dataset']
        r['digest']=sha(src)
        r['match']=src.stat().st_size==int(r['bytes']) and r['digest']==r['sha256']
    cwrite('source/phase5_evidence_162.csv',ledger)
    assert all(r['match'] for r in ledger)
    links={'A':'P0','B':'P5','C':'P5','D':'P5','E':'P5/P6','F':'P5','G':'P1','H':'P7','I':'P2','J':'P8','K':'P8','L':'P3/P4','M':'P6/P9','N':'P9','O':'P8/P9','P':'wave_stress/P9','Q':'P9'}
    cwrite('source/phase5_status_17.csv',[dict(**r,new_scope=links[r['stage']]) for r in ph])
    listings=[]
    for tag,files in {'CROSSING':['EXPERIMENT_STATUS.csv','FINAL_REPORT.md','LIMITATIONS.md','experiment_matrix.csv'],
       'SPATIAL':['EXPERIMENT_STATUS.csv','FINAL_REPORT.md','native_simulation_ledger.csv','numerical_convergence.csv','crosstalk_coverage.csv','evidence/frozen_jobs.csv','evidence/native_failures.csv','evidence/stopped_queues.csv'],
       'Phase5':['EXPERIMENT_STATUS.csv','OPTICAL_EVIDENCE_LEDGER.csv','MASTER_RESEARCH_REPORT.md','REMAINING_LIMITATIONS.md'],
       'ZERO':['study_summary.csv','README.md','result/validation.json','result/routes_ramp.json'],
       'INCLINED':['README.md','direct_8204/audit.json','direct_8204/results.csv','direct_8204/bends.csv'],
       'FINAL':['RSOFT_FINAL_REPORT.md','LIMITATIONS.md','OPTICAL_DATABASE_GUIDE.md']}.items():
        for f in files:
            p=ROOTS[tag]/f
            assert p.exists(),p
            listings.append(dict(project=tag,path=str(p),relative=f,bytes=p.stat().st_size,sha256=sha(p),rows=sum(1 for z in rows(p)) if p.suffix=='.csv' else None))
    cwrite('source/key_sources.csv',listings)
    return dict(crossing=Counter(v['closeout_status'] for v in typed),research_stage5=Counter(v['scientific_status'] for v in ph),primary_files=len(listings))
def main():
    cwrite('source/original_roots.csv',[dict(group=k,location=str(p),available=p.is_dir()) for k,p in ROOTS.items()])
    info=dict(source_roots={k:str(v) for k,v in ROOTS.items()},legacy_raw={k:str(v) for k,v in CR.items()},spatial_raw=RAW,utc=utc(),
              parameter_count=parameters(),status=project_status(),document_review=source_files())
    jwrite('SOURCE_REVIEW.json',info)
if __name__=='__main__':main()
