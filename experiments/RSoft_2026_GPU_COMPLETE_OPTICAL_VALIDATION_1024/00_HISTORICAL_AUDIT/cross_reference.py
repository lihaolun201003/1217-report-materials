"""Static cross-study path review. Resolves symbolic path expressions without
importing study modules. Static analysis does not prove branch execution.
"""
from audit_common import *
import ast,urllib.parse,warnings
R=D.parent
folders=[WORK/'experiments',WORK/'1217-report-materials/experiments',WORK/'仿真',EX,
         HOME/'rsoft-crossing-closeout-integrate/experiments',*(HOME/f'rsoft-crossing-p{i}/experiments' for i in range(1,5))]
groups={r['group']:Path(r['location'])for r in rows(D/'source/original_roots.csv')}
for d in R.glob('??_*'):
    if d.is_dir():groups['new_'+d.name[:2]]=d
TOKEN=re.compile(r'(?<!\w)(?:RSoft_(?:FINAL|OPTICAL_VALIDATION_(?:1024|PHASE\d)|CROSSING_ANGLE_CONVERGENCE|SPATIAL_BEND_LOSS_AND_OPTIMAL_ROUTING_1024)|[A-Za-z]\w{3,}_1024|[01]\d_[A-Z][A-Z_0-9]+)(?!\w)')
SFX={'.py','.pyw','.csv','.json','.jsonl','.txt','.md','.ps1','.dat','.ind','.fld','.m00','.nef','.tmn','.mon','.gz','.npz','.npy','.sqlite','.cpp','.h','.png','.pdf','.svg'}
def norm(p):return Path(os.path.abspath(str(p)))
def classify(p):
    for k,d in groups.items():
        if p.is_relative_to(d):return k
    if p.is_relative_to(R):return 'new_shared'
    if p.is_relative_to(RAW):return 'native_sp3d'
    for d in folders:
        if p.is_relative_to(d):
            a=p.relative_to(d).parts
            return 'secondary/'+a[0]if a else 'experiments'
    if p.is_relative_to(HOME):return 'outside_inventory'
    return 'system_or_other'
def sources():
    files={}
    for x in rows(D/'source/document_and_code.csv'):
        f=Path(x['file']);files[f]=dict(project=x['project'],record='archive',source_path=x['relative'],digest=x['sha256'])
    for tag,p in groups.items():
        if not tag.startswith('new_'):continue
        for base in [p,p/'reconstructed',p/'scalar_lib',p/'wave_src']:
            if not base.is_dir():continue
            for f in sorted(base.iterdir()):
                if f.is_file()and f.suffix.lower()in ('.py','.md','.ps1'):
                    files[f]=dict(project=tag,record='2026',source_path=f.relative_to(R).as_posix(),digest=sha(f))
    return files
def literal(n,scope):
    if isinstance(n,ast.Constant)and isinstance(n.value,(int,str)):return n.value
    if isinstance(n,ast.Name):return scope.get(n.id)
    if isinstance(n,ast.Subscript)and isinstance(n.value,ast.Attribute)and n.value.attr=='parents':
        loc=literal(n.value.value,scope);i=literal(n.slice,scope)
        if isinstance(loc,Path)and isinstance(i,int) and 0<=i<len(loc.parents):return loc.parents[i]
    if isinstance(n,ast.Attribute):
        loc=literal(n.value,scope)
        if isinstance(loc,Path)and n.attr in ('parent','name','stem'):return getattr(loc,n.attr)
    if isinstance(n,ast.Call):
        fn=ast.unparse(n.func)
        if fn in ('Path.home','pathlib.Path.home')and not n.args:return HOME
        if fn in ('Path','pathlib.Path') and n.args:
            vs=[literal(x,scope)for x in n.args]
            if all(isinstance(t,(Path,str))for t in vs):return Path(*vs)
        if fn in ('os.environ.get','os.getenv')and len(n.args)==2:return literal(n.args[1],scope)
        if fn=='str'and len(n.args)==1:
            v=literal(n.args[0],scope)
            if isinstance(v,Path):return str(v)
        if isinstance(n.func,ast.Attribute):
            p=literal(n.func.value,scope)
            if isinstance(p,Path):
                method=n.func.attr
                if method in ('resolve','absolute','expanduser')and p.is_absolute():return norm(p)
                args=[literal(t,scope)for t in n.args]
                if method in ('with_suffix','with_name','joinpath')and all(isinstance(t,str)for t in args):
                    try:return getattr(p,method)(*args)
                    except (TypeError,ValueError):pass
    if isinstance(n,ast.BinOp):
        a=literal(n.left,scope);b=literal(n.right,scope)
        if isinstance(n.op,ast.Div)and isinstance(a,Path)and isinstance(b,(Path,str)):return a/b
        if isinstance(n.op,ast.Add)and isinstance(a,str)and isinstance(b,str):return a+b
    return None
def paths(tree,file):
    scope={'__file__':str(file)}
    # Top-level, straight-line definitions only. No function calls or imports.
    for n in tree.body:
        if isinstance(n,ast.Assign):
            value=literal(n.value,scope)
            for k in n.targets:
                if isinstance(k,ast.Name):scope[k.id]=value
    snippets=set()
    for n in ast.walk(tree):
        if not isinstance(n,(ast.Call,ast.BinOp,ast.Constant)):continue
        if isinstance(n,ast.Constant):
            candidate=n.value if isinstance(n.value,str)else''
            if not re.match(r'(?i)^[a-z]:[/\\]',candidate)or len(candidate)>700 or '\n'in candidate:continue
            p=Path(candidate)
        else:
            p=literal(n,scope)
            if not isinstance(p,Path):continue
        if not p.is_absolute()or '\x00'in str(p)or any(x in str(p) for x in ('*','?','{','}','%')):continue
        p=norm(p)
        if p.suffix.lower()not in SFX and not TOKEN.fullmatch(p.name):continue
        if p==file or (n.lineno,p)in snippets:continue
        snippets.add((n.lineno,p))
        yield n.lineno,p
def alternatives(p):
    hits=[]
    for i,x in enumerate(p.parts):
        if not TOKEN.fullmatch(x):continue
        for folder in [*folders,*(g.parent for g in groups.values() if g.name.casefold()==x.casefold())]:
            q=folder.joinpath(*p.parts[i:])
            if q!=p and q.exists()and q not in hits:hits.append(q)
    return [str(q)for q in hits]
def markdown(file,s):
    for i,line in enumerate(s.splitlines(),1):
        for val in re.findall(r'\]\(([^)]+)\)',line):
            val=urllib.parse.unquote(val).replace('\\','/').strip('<>').split('#')[0].strip()
            if not val or re.match(r'^(?:https?|mailto|file|plugin):',val,re.I):continue
            if any(t in val for t in ('{','}','[',']','*','?','<','>','|',chr(96),'\x00')):continue
            if len(val)>350:continue
            if re.match('^/[a-z]:/',val,re.I):val=val[1:]
            yield i,norm(file.parent/val)
def scan():
    source=sources();refs=[];symbolic=[];error=[]
    root_options=defaultdict(list)
    for k,v in groups.items():root_options[v.name.casefold()].append(str(v))
    for d in folders:
        if d.is_dir():
            for f in d.iterdir():
                if f.is_dir():root_options[f.name.casefold()].append(str(f))
    for tag in ('ZERO','INCLINED'):
        base=groups[tag]
        for f in base.glob('*1024'):
            if f.is_dir():root_options[f.name.casefold()].append(str(f))
    for file,record in source.items():
        if file.suffix.lower()not in ('.md','.py','.cpp','.ps1','.c','.cs','.h','.m','.pyw'):continue
        try:
            s=file.read_text(encoding='utf-8-sig',errors='replace')
            if file.suffix.lower()=='.py':
                with warnings.catch_warnings():
                    warnings.simplefilter('ignore')
                    tree=ast.parse(s)
                q=paths(tree,file);kind='static_expression'
            elif file.suffix.lower()=='.md':
                q=markdown(file,s);kind='markdown'
            else:q=[];kind='other'
            for i,p in q:
                target=classify(p)
                if kind=='static_expression'and target==record['project']:continue
                available=p.exists()
                alt=alternatives(p)if not available else []
                if available:state='LOCATED'
                elif alt:state='ALTERNATE_LOCATOR_NEEDS_IDENTITY_CHECK'
                elif record['record']=='2026' and p.is_relative_to(R):state='DYNAMIC_OUTPUT_OR_STALE_REFERENCE'
                else:state='MISSING_LITERAL_OR_TEMPLATE'
                refs.append(dict(**record,line=i,kind=kind,referenced=str(p),target_group=target,
                  within_group=target==record['project'],available=available,alternates=alt,classification=state))
            for i,line in enumerate(s.splitlines(),1):
                for token in set(TOKEN.findall(line)):
                    if groups[record['project']].name==token:continue
                    choices=sorted(set(root_options.get(token.casefold(),[])))
                    symbolic.append(dict(**record,line=i,token=token,existing_roots=choices,line_excerpt=line[:190],
                         scope='textual token only'))
        except Exception as e:error.append(dict(**record,error=repr(e)))
    cwrite('references/static_and_markdown.csv.gz',refs)
    cwrite('references/static_unresolved.csv',[r for r in refs if not r['available']],list(refs[0]))
    cwrite('references/project_tokens.csv.gz',symbolic)
    cwrite('references/reference_read_errors.csv',error,['project','record','source_path','digest','error'])
    blocks=[]
    for token in sorted(set(x['token']for x in symbolic)):
        rs=[x for x in symbolic if x['token']==token]
        blocks.append(dict(token=token,hits=len(rs),archives=sorted(set(x['project'] for x in rs)),existing_roots=rs[0]['existing_roots']))
    cwrite('references/project_directory_candidates.csv',blocks)
    meta=dict(utc=utc(),scripts_and_notes=len(source),read_errors=len(error),
         references=Counter(r['record']+'/'+r['kind']+'/'+r['classification']for r in refs),total_static_references=len(refs),
         cross_group_mentions=len(symbolic),directory_tokens=len(blocks),unlocated_tokens=[r['token']for r in blocks if not r['existing_roots']],
         limitation='Static analysis of resolvable paths. Markdown references may lead to publication-only attachments. Do not equate a located path with scientific acceptance.')
    jwrite('references/PROVENANCE.json',meta);print(meta)
if __name__=='__main__':scan()
