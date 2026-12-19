"""Resolve scheduled commands, dependency edges and input-file references.
Old roots are strictly read-only. This module does not execute project scripts.
"""
from source_scope import *
from source_decision import file_group,shortpath,history_manifest
from graphlib import TopologicalSorter,CycleError
from functools import lru_cache
R=D.parent;SEC=D/'references'
FILE_OPTION=re.compile(r'(?im)^[ \t]*([\w.]*file(?:name)?(?:_\d+)?)\s*=\s*([^\r\n!]+)')
START_DATA=re.compile(r'(?i)\.(?:dat|fld|ind|m\d+|txt|csv|json|py|npy|npz|bin|gz|mon|tmn)$')
def path(base,s):return Path(os.path.abspath(os.path.join(str(base),str(s).strip("'\""))))
def get_jobs():
    db=sqlite3.connect('file:'+(R/'17_AUTOMATION/jobs.sqlite').as_posix()+'?mode=ro',uri=True)
    try:return {k:(st,json.loads(x))for k,st,x in db.execute('select id,state,spec from jobs order by rowid')}
    finally:db.close()
def current_graph(jobs):
    starts={};allpaths={};refs=[];files=[];edges=[]
    for d in sorted(R.glob('??_*')):
        if not d.is_dir():continue
        for q in sorted(d.glob('*.queue.jsonl')):
            sent=q.read_text(encoding='utf-8-sig')
            for line_no,l in enumerate(sent.splitlines(),1):
                if not l.strip():continue
                v=json.loads(l);k=v['id']
                starts.setdefault(k,[]).append((q.relative_to(R).as_posix(),line_no,v))
    out=[];g=TopologicalSorter()
    for k,(state,spec) in jobs.items():
        cwd=path(R,spec['cwd']);cmd=spec['cmd'];args=[];issues=[]
        if not cwd.is_dir():issues.append('working_directory_missing')
        if not cwd.is_relative_to(R):issues.append('external_working_directory')
        ds=spec.get('deps',[])
        g.add(k,*ds)
        for prev in ds:
            known=prev in jobs
            before=jobs[prev][0] if known else None
            source=jobs[prev][1]['cwd'][:2]if known else None
            if not known:issues.append('unknown_dep')
            edges.append(dict(id=k,section=spec['cwd'][:2],state=state,depends_on=prev,source_section=source,source_state=before,
                 previous_present=known,cross_section=known and source!=spec['cwd'][:2]))
        ispy=Path(cmd[0]).stem.casefold()=='python'
        for arg in cmd[1:]:
            if not isinstance(arg,str)or not START_DATA.search(arg):continue
            if arg.startswith(('-','+')) and '='not in arg:continue
            v=arg.split('=',1)[-1]
            if v.startswith(('https:','http:')):continue
            file=path(cwd,v)
            exists=file.is_file()
            internal=file.is_relative_to(R);shown=file.relative_to(R).as_posix()if internal else str(file)
            is_script=file.suffix.lower()=='.py' and ispy
            is_ind=file.suffix.lower()=='.ind'
            if is_script and not exists:issues.append('launcher_script_missing')
            if is_ind and not exists:issues.append('native_input_waiting' if ds and state in ('NOT_STARTED','BLOCKED') else'native_input_missing')
            src=shown[:2] if internal else 'EXTERNAL'
            recent=allpaths.get(file)
            if exists and is_script and recent is None:allpaths[file]=recent=sha(file)
            files.append(dict(id=k,section=spec['cwd'][:2],state=state,cmd_path=arg,role='script'if is_script else'input_deck'if is_ind else'argument',
                 resolved=shown,source_section=src,cross_section=src!=spec['cwd'][:2],exists=exists,script_sha256=recent))
            args.append(shown)
        if ispy and not any(str(s).lower().endswith('.py')for s in cmd)and '-m'not in cmd:issues.append('no_script_argument')
        refs=starts.get(k,[])
        if refs:
            same=any((s['cmd'],s['cwd'])==(cmd,spec['cwd'])for q,i,s in refs)
            if not same:issues.append('command_or_cwd_revised')
        else:same=None
        out.append(dict(id=k,section=spec['cwd'][:2],lane=spec['lane'],state=state,cwd=spec['cwd'],manifest_sites=[(q,i)for q,i,v in refs],
             source_command_match=same,dependency_count=len(ds),resolved_paths=args,issues=issues))
    unmatched=[dict(id=k,manifest=f,line=i)for k,z in starts.items()if k not in jobs for f,i,v in z]
    try:ordered=tuple(g.static_order());cycle=[]
    except CycleError as e:cycle=e.args[1];ordered=[]
    cwrite('references/current_jobs.csv',out)
    cwrite('references/declared_dependencies.csv.gz',edges)
    cwrite('references/current_command_paths.csv.gz',files)
    cwrite('references/cross_section_edges.csv',[r for r in edges if r['cross_section']],list(edges[0]))
    cwrite('references/unmatched_manifest_rows.csv',unmatched,['id','manifest','line'])
    cwrite('references/job_issues.csv',[r for r in out if r['issues']],list(out[0]))
    return dict(jobs=len(out),registered_unique_manifests=len(starts),manifest_rows=sum(len(t)for t in starts.values()),
           unmatched_manifest_refs=len(unmatched),dependency_edges=len(edges),cross_section_edges=sum(r['cross_section']for r in edges),
           missing_dependency_ids=sum(not r['previous_present']for r in edges),cycle=cycle,topologically_resolved=len(ordered),
           command_paths_checked=len(files),unique_python_entrypoints=len(allpaths),
           issues=Counter(v for r in out for v in r['issues']),missing_path_classes=Counter((r['role']+'/'+r['state'])for r in files if not r['exists']))
def collect_decks(jobs,archive):
    if not archive:
        for k,(st,x) in jobs.items():
            exe=Path(x['cmd'][0]).stem.lower()
            if exe not in ('bsimw32','femsim','fullwave'):continue
            folder=R/x['cwd'];p=next((folder/v for v in x['cmd']if v.endswith('.ind')),folder/'design.ind')
            if not p.is_file():continue
            receipt=folder/'task.json'
            pin=jread(receipt).get('inputs',{})if receipt.is_file()and st=='COMPLETED'else{}
            yield dict(id=k,archive='2026',section=x['cwd'][:2],state=st,source=p.relative_to(R).as_posix(),n_deps=len(x.get('deps',[]))),p,x['cmd'],pin
    else:
        data=history_manifest()
        for t in rows(D/'source/historical_source_declarations.csv.gz'):
            label=t['archive'];section=t['section'];rel=t['source_path'];p=oldroot(label,section)/rel
            key=label+':'+section+':'+t['source_index_row']
            pin=data[label,section,shortpath(rel.replace('\\','/').rpartition('/')[0])]
            yield dict(id=key,archive=label,section=section,state='OBSERVED'if t['has_monitor']=='True'else'INPUT_LOCATOR',
                       source=rel,n_deps=None),p,[],pin
def references(body,args):
    fields=defaultdict(set)
    for k,v in FILE_OPTION.findall(body+'\n'+'\n'.join(args)):
        value=v.strip(" \t\"'");field=k.casefold()
        if value.isdigit()or value in ('','0.0','0.','None'):continue
        if not START_DATA.search(value) and not any(s in value for s in ('/','\\')):continue
        fields[value].add(field)
        if field in ('launch_file','monitor_file'):
            for sibling in file_group(value):
                if sibling!=value:fields[sibling].add('linked_vector_component')
    return fields
def scan_decks(jobs,archive=False):
    hashcache={};records=[];missing=[];stats=Counter();ids=set();unique=set()
    for meta,p,args,pins in collect_decks(jobs,archive):
        data=p.read_bytes();ids.add(meta['id']);digest=sha(data)
        refs=references(data.decode('utf8',errors='replace'),args)
        files={};flag=Counter();external=[]
        for name,kinds in refs.items():
            target=path(p.parent,name);expected=pins.get(name)
            linked='linked_vector_component'in kinds and len(kinds)==1
            outside=not target.is_relative_to(p.parent)
            if outside:external.append(str(target))
            if target.is_file():
                st=target.stat()
                ck=(st.st_dev,st.st_ino,st.st_size,st.st_mtime_ns)
                if ck not in hashcache:hashcache[ck]=sha(target)
                h=hashcache[ck];unique.add(h)
                if expected:status='MATCHED'if expected==h else'PIN_MISMATCH'
                else:status='PRESENT_UNPINNED'
                files[name]=h
            else:
                h=None
                if archive:status='ARCHIVE_LOCATOR_ONLY'if meta['state']=='INPUT_LOCATOR'else'HISTORICAL_FILE_MISSING'
                elif meta['state']in ('NOT_STARTED','BLOCKED')and meta['n_deps']:status='PENDING_PRODUCER'
                else:status='CURRENT_FILE_MISSING'
            if status not in ('MATCHED','PRESENT_UNPINNED')or outside:
                missing.append(dict(**meta,parameter=sorted(kinds),name=name,implied_sibling=linked,expected=expected,observed=h,
                    path=str(target),outside_working_folder=outside,status=status))
            flag[status]+=1;stats[status]+=1
        records.append(dict(**meta,deck_sha256=digest,file_refs=len(refs),found=len(files),files=sorted(refs),outside_folder=external,
                    field_set_sha256=uid(files),disposition=flag))
    prefix='historical' if archive else 'current'
    cwrite('references/'+prefix+'_deck_dependencies.csv.gz',records)
    columns=list(records[0])[:6]+['parameter','name','implied_sibling','expected','observed','path','outside_working_folder','status']
    cwrite('references/'+prefix+'_deck_review.csv',missing,columns)
    return dict(audited_deck_locators=len(ids),named_or_implied_field_files=sum(stats.values()),unique_field_digests=len(unique),
       filesystem_signatures_hashed=len(hashcache),field_path_receipts=stats,external_references=sum(len(v['outside_folder'])for v in records),
       missing_deck_groups=Counter(v['archive']+'/'+v['status'] for v in missing))
def main():
    jobs=get_jobs()
    if '--history'not in sys.argv or '--current'in sys.argv:
        g=current_graph(jobs);print('graph',g,flush=True)
        jwrite('references/CURRENT_GRAPH.json',dict(utc=utc(),**g))
        c=scan_decks(jobs);print('2026',c,flush=True)
        jwrite('references/CURRENT_FIELD_REFERENCES.json',dict(utc=utc(),**c))
    if '--history'in sys.argv:
        h=scan_decks({},True);print('history',h,flush=True)
        jwrite('references/HISTORICAL_FIELD_REFERENCES.json',dict(utc=utc(),**h))
if __name__=='__main__':main()
