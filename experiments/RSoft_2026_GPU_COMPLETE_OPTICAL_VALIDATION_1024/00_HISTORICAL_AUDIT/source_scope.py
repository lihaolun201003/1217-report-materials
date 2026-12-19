"""Audit launch-scope declarations. No solver or queue changes."""
from audit_common import *
import sqlite3
LOCAL=re.compile(r'(?ims)^[ \t]*launch_field[ \t]+(\d+)[ \t]*\r?\n(.*?)^[ \t]*end[ \t]+launch_field[ \t]*\r?$')
KEY=re.compile(r'(?im)^[ \t]*((?:fdtd_)?launch_[a-z0-9_.]+)[ \t]*=[ \t]*([^\r\n]+)')
SCOPE=D/'source'
def attr(s):return {k.lower():v.strip()for k,v in KEY.findall(s)}
def summarize(raw,args):
    s=raw.decode('utf8',errors='replace')
    blocks=[attr(q)for i,q in LOCAL.findall(s)]
    rest=LOCAL.sub('',s);global0=attr(rest);opts=attr('\n'.join(args))
    g={**global0,**opts}
    local=blocks[0]if blocks else {}
    typeG=g.get('launch_type');typeL=local.get('launch_type')
    if typeG or g.get('launch_file'):
        kind='global_and_local'if blocks else'global_only'
    elif typeL or local.get('launch_file'):
        kind='local_only'
    else:kind='no_explicit_type'
    conflicts={k:[g[k],local[k]]for k in set(g)&set(local) if g[k]!=local[k]}
    name=g.get('launch_file')or local.get('launch_file')or''
    prior=typeG or typeL or ''
    own=dict(declaration=kind,launch_type=prior,launch_file=name,global_position_z=g.get('launch_position_z'),
             local_position_z=local.get('launch_position_z'),local_launch_blocks=len(blocks),
             global_declarations=g,local_declarations=blocks,parameter_conflicts=conflicts)
    if name:
        if name.lower()in ('basis0.dat','basis1.dat','basis2.dat'):ft='scalar_basis'
        elif re.search(r'\.m\d\d|^mode_|^tm_|^odd_|^m\d\d',name,re.I):ft='vector_mode'
        elif re.search(r'incident|input|handoff|\.fld|\.dat|\.f\w+|laser|mix|phase|_ex|_ey',name,re.I):ft='specific_field'
        else:ft='other_file'
    elif 'FILE'in prior:ft='file_without_resolved_path'
    elif 'WGMODE'in prior:ft='wg_mode'
    elif prior:ft='other_launch'
    else:ft='no_launch_type'
    own['file_kind']=ft
    return own
def quickread(p,raw=None):
    with p.open(encoding='ascii',errors='replace')as f:
        headers=[f.readline().split(':',1)[-1].split()for _ in range(5)]
        data=f.readline().split()
    if not data or not headers[0]or len(data)!=len(headers[0])+1:return {}
    vals=[];file_ord={}
    if raw:
        for index,body in re.findall(rb'(?ms)^monitor\s+(\d+)\s*\n(.+?)^end monitor',raw):
            source=re.search(rb'(?m)^\s*monitor_file\s*=\s*basis([0-2])\.dat\s*$',body)
            if source:file_ord[index.decode()]=int(source[1])
    for i,v in enumerate(headers[0]):
        vals.append(dict(id=v,path=headers[1][i],kind=headers[2][i],mode=headers[-1][i],
                         file_mode=file_ord.get(v),value=float(data[i+1])))
    guided=[v for v in vals if v['path']=='1'and v['kind']=='FILE_POWER']
    inputs={}
    for v in guided:
        ix=v['file_mode']if v['file_mode']is not None else int(v['mode'])if v['mode'].isdigit()else None
        inputs.setdefault(ix,v['value'])
    total=next((v['value'] for v in vals if v['kind']=='TOTAL_POWER'and v['path']=='0'),None)
    return dict(z_um=float(data[0]),fund=inputs.get(0),oddX=inputs.get(1),oddY=inputs.get(2),window=total,n_channels=len(vals),first_values=vals[:8])
def calculate(spec,folder,entry,raw,archive):
    d=summarize(raw,spec['cmd']);d.update(entry)
    d['input_sha256']=sha(raw)
    engine=entry.get('engine')or ''
    obs=None
    monitor=folder/'out.mon'
    if engine=='beamprop'and (not archive or entry['input_name']=='design.ind')and monitor.is_file():
        try:obs=quickread(monitor,raw)
        except Exception as exc:obs=dict(read_error=repr(exc))
    d['entry_observation']=obs
    stripped=LOCAL.sub('',raw.decode('utf8',errors='replace').replace('\r\n','\n'))
    d['normalized_without_source']=sha('\n'.join(x.strip()for x in stripped.splitlines()if x.strip()and not KEY.match(x)).encode('utf-8'))
    index=any(x.startswith(('index_profile=1','fdtd_index_profile=1'))for x in spec['cmd'])
    if engine=='femsim':priority='eigenmode_no_launch'
    elif index:priority='index_only_no_propagation'
    elif d['parameter_conflicts']:priority='check_global_local_conflict'
    elif d['declaration']=='local_only':
        if d['file_kind']=='scalar_basis':
            mode=int(d['launch_file'][-5]);p=(obs or {}).get(('fund','oddX','oddY')[mode])
            priority='file_mode_entry_pass_only'if p is not None and p>.9995 else'file_mode_requires_negative_control'
        elif d['file_kind'] in ('specific_field','vector_mode','other_file','file_without_resolved_path'):
            priority='complex_or_vector_source_requires_control'
        elif d['file_kind']=='wg_mode':priority='wg_position_requires_control'
        else:priority='other_local_to_review'
    elif d['declaration']=='no_explicit_type':priority='implicit_source_or_geometry_only'
    else:priority='global_explicit_review_separately'
    d['initial_review']=priority
    return d
def run_current():
    db=sqlite3.connect('file:'+(D.parent/'17_AUTOMATION/jobs.sqlite').as_posix()+'?mode=ro',uri=True)
    jobs=list(db.execute("select id,state,spec from jobs where lane in ('cpu','gpu') order by rowid"))
    db.close()
    records=[];missing=[]
    for k,state,j in jobs:
        spec=json.loads(j)
        exe=Path(spec['cmd'][0]).name.lower();e={'bsimw32.exe':'beamprop','fullwave.exe':'fullwave','femsim.exe':'femsim'}.get(exe)
        if not e:continue
        folder=D.parent/spec['cwd']
        p=next((folder/f for f in spec['cmd']if f.lower().endswith('.ind')),folder/'design.ind')
        summary=dict(id=k,section=spec['cwd'][:2],engine=e,state=state,input_path=p.relative_to(D.parent).as_posix())
        if not p.is_file():
            missing.append(summary);continue
        rec=calculate(spec,folder,summary,p.read_bytes(),False)
        records.append(rec)
    cwrite('source/current_source_declarations.csv',records)
    cwrite('source/current_source_inputs_pending.csv',missing,['id','section','engine','state','input_path'])
    refs=Counter(t['section']+'/'+t['engine']+'/'+t['initial_review']for t in records)
    concern=[t for t in records if t['declaration']=='local_only' or t['parameter_conflicts']]
    cwrite('source/current_local_and_conflicting.csv',concern)
    meta=dict(utc=utc(),audited_current_native=len(records),missing_inputs=len(missing),declarations=Counter(r['declaration']for r in records),
              by_section_engine_priority=refs,concerns=Counter(r['section']+'/'+r['initial_review']for r in concern))
    jwrite('source/CURRENT_SOURCE_SCOPE.json',meta)
    print('2026',len(records),len(missing),meta['concerns'],flush=True)
def oldroot(label,src):
    if label=='P1-4':return PHASES[int(src)]
    if label=='P5':return P
    if label=='crossing':return CR[src]
    if label=='sp3d-prior':return EX.parent
    if label=='sp3d-release':return S
    return RAW
def run_history():
    records=[];families=Counter()
    for source in sorted((D/'readback').glob('*.csv.gz')):
        label=source.name.split('.')[0]
        for r in rows(source):
            if not r['relative_path'].lower().endswith('.ind'):continue
            path=oldroot(label,r['source_id'])/r['relative_path']
            body=path.read_bytes()
            assert sha(body)==r['observed_sha256'],path
            sim=re.search(rb'(?im)^\s*sim_tool\s*=\s*([_\w]+)',body)
            solver=sim[1].decode() if sim else ''
            e='fullwave'if 'FDTD'in solver or 'FULLWAVE'in solver else'beamprop' if 'BEAM' in solver else'femsim' if 'FEM'in solver else solver.lower()
            if not e:
                e='fullwave'if b'fdtd_'in body else'beamprop'if b'launch_field'in body else 'unspecified'
            folder=path.parent
            stage=r['source_id'];launch_cmd=[]
            execution=folder/'execution.json'
            if path.name=='design.ind' and execution.exists():
                try:
                    q=jread(execution);launch_cmd=q.get('args',q.get('command',[]))
                    if not isinstance(launch_cmd,list):launch_cmd=[]
                    launch_cmd=[str(s)for s in launch_cmd]
                except Exception:pass
            spec=dict(cmd=launch_cmd)
            summary=dict(archive=label,section=stage,engine=e,input_name=path.name,design_type=solver,
                   has_monitor=path.name=='design.ind'and ((folder/'out.tmn').exists()or(folder/'out.mon').exists()),
                   source_path=r['relative_path'],source_index_row=r['index_line'])
            records.append(calculate(spec,folder,summary,body,True))
        print(label,len(records),flush=True)
    concerns=[r for r in records if r['declaration']=='local_only'or r['parameter_conflicts']]
    cwrite('source/historical_source_declarations.csv.gz',records)
    cwrite('source/historical_local_and_conflicting.csv.gz',concerns)
    note=dict(utc=utc(),design_references=len(records),unique_digest=len(set(t['input_sha256']for t in records)),
         local_or_conflicting=len(concerns),declarations=Counter(r['declaration']for r in records),
         concern_by_archive=Counter(t['archive']+'/'+t['section']+'/'+t['engine']+'/'+t['initial_review']for t in concerns),
         measured_concerns=Counter(t['archive']+'/'+t['engine']+'/'+t['initial_review']for t in concerns if t['has_monitor']))
    jwrite('source/HISTORICAL_SOURCE_SCOPE.json',note);print(note['measured_concerns'])
if __name__=='__main__':
    if '--history'not in sys.argv or '--current'in sys.argv:run_current()
    if '--history'in sys.argv:run_history()
