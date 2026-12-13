"""Portable integrity check. No solver installation or scientific Python needed.
SHA256SUMS covers every file including MANIFEST except itself. MANIFEST indexes
the payload only. Neither file contains a digest that depends on itself.
"""
from pathlib import Path,PurePosixPath
from collections import Counter
import hashlib,os,json,sys,gzip,zipfile,ast,subprocess,re,argparse,csv
from urllib.parse import unquote
ROOT=Path(__file__).resolve().parent.parent
INDEX='MANIFEST.json'
SUM='SHA256SUMS.txt'
AUDIT='evidence/audit/packaging.json'
DB='08_optical_database_v3/RSoft_7um_1310nm_OpticalDB_v3.0'
NEED=('README.md EXECUTIVE_SUMMARY.md FINAL_REPORT.md FINAL_RESULTS_TABLE.md EXPERIMENT_STATUS.csv '
      'native_simulation_ledger.csv geometry_inventory.csv numerical_convergence.csv model_validation.csv '
      'board_comparison.csv per_route_loss.csv crosstalk_coverage.csv milp_comparison.csv pareto_front.csv '
      'optimality_certificate.json REPRODUCE.md evidence/native_inventory.json evidence/auxiliary_inventory.json '
      'evidence/native_files.csv.gz evidence/auxiliary_files.csv.gz 15_final_report/RESEARCH_BRIEF.pdf '
      '15_final_report/route-viewer.html evidence/audit/independent_budget.json 09_board_evaluation/optical_gate.json '
      'evidence/supplemental_inventory.csv evidence/audit/acceptance.json evidence/audit/local_readback.json '
      'evidence/audit/figure_replay.json evidence/dispatch_audit.json scripts/export_design.py scripts/verify_local.py').split()
IGNORE={INDEX,SUM}
ALLOWED={'.py','.csv','.md','.log','.ind','.gz','.png','.pdf','.html','.json','.jsonl','.dat','.npz','.nef','.txt','.svg','.mps','.lp','.xml'}
MAX=95*1024*1024
BAD=(
    (b'github_pat_',rb'github_pat_[0-9a-z_]{19,}'),
    (b'gh',rb'\bgh[pours]_[a-z0-9]{25,}'),
    (b'sk-',rb'\bsk-[a-z0-9_-]{25,}'),
    (b'-----begin',rb'-----begin [a-z0-9 ]*private key'),
    (b'authorization:',rb'authorization:\s*(?:bearer|basic)\s+\S{12,}'),
    (b'://',rb'://[^/\s@]{1,140}:[^/\s@]{1,140}@'),
    (b'password',rb'password\s*[=:]\s*[\x22\x27]?[^\s\x22\x27]{6,}'),
    (b'users',rb'(?:[a-z]:(?:/|\\+)users|/users|/home)(?:/|\\+)[^/\s\\]+(?:/|\\+)'),
    (b'license',rb'(?:[a-z]+_license_file|rsoft_license)\s*=\s*[^\s,]{3,}'),
    (b'server ',rb'(?m)^server\s+[.\w-]+\s+(?:[0-9a-f]{10,}|any)\s+\d{3,}'),
)
def need(ok,what):
    if not ok:raise ValueError(what)
def load(name):
    return json.loads((ROOT/name).read_text(encoding='utf-8-sig'))
def write(name,obj):
    b=(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n').encode()
    path=ROOT/name;temp=path.with_suffix('.part'+str(os.getpid()));temp.write_bytes(b);temp.replace(path)
def entries():
    seen=set()
    for p in sorted(ROOT.rglob('*'),key=lambda a:a.as_posix()):
        if '__pycache__' in p.parts:continue
        need(not p.is_symlink(),('external link',p.name))
        if p.is_dir():continue
        rel=p.relative_to(ROOT).as_posix()
        if rel in IGNORE:continue
        need(rel.casefold() not in seen and rel.strip()==rel and not set('\n\r\t\\:').intersection(rel),('unsafe name',rel))
        seen.add(rel.casefold())
        yield rel,p
def digest(p,alg='sha256',header=b''):
    h=hashlib.new(alg,header)
    with p.open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()
def patterns(name,data,python=False):
    raw=data.lower()
    for i,(s,r) in enumerate(BAD):
        if s in raw and re.search(r,raw):raise ValueError(('sensitive input or local path',name,i))
    if not python and b'@' in raw and re.search(rb'[\w.+-]+@[a-z0-9][a-z0-9.-]{1,80}\.(?:cn|net|com|org|edu)\b',raw):
        raise ValueError(('inspect mail address',name))
def links(name,text,complete):
    # Local file targets in the study. References to the baseline outside
    # this directory are allowed only inside the repository.
    count=0
    for part in re.findall(r'\]\(([^)\r\n]+)\)',text):
        if part.startswith(('http://','https://','mailto:','#')):continue
        if part.startswith(('$','\\','{')):continue
        path=unquote(part.split('#')[0].split('?')[0].strip('<> '))
        need(not Path(path).is_absolute(),('absolute link',name,path))
        target=(ROOT/name).parent.joinpath(path).resolve()
        need(target.is_relative_to(ROOT.parent.parent.resolve()),('link outside repository',name,path))
        if complete:need(target.exists(),('broken link',name,path))
        count+=1
    return count
def audit(done):
    ok=Counter();fail=[];tally=Counter()
    for name,p in entries():
        if name==AUDIT:continue
        s=p.suffix.lower()
        try:
            if name not in ('.gitattributes','.gitignore'):
                need(s in ALLOWED or name=='02_native_rsoft_models/paired/decks.zip',('unlisted type',name))
            size=p.stat().st_size
            need(size<MAX,('large',name,size))
            need(size>0 or s in ('.log','.txt'),('empty',name))
            if s in ('.png','.pdf'):
                with p.open('rb') as f:
                    need(f.read(8).startswith(b'%PDF-' if s=='.pdf' else b'\x89PNG\r\n\x1a\n'),('format',name))
                ok[s]+=1
            elif s=='.zip':
                with zipfile.ZipFile(p) as f:
                    need(f.testzip() is None and len(f.namelist())==len(set(f.namelist())),('deck archive CRC or duplicate',name))
                    for item in f.infolist():
                        need(re.fullmatch(r'[0-9a-f]{64}\.ind',item.filename) and 0<item.file_size<1000000,('deck member',item.filename))
                        body=f.read(item)
                        need(hashlib.sha256(body).hexdigest()+'.ind'==item.filename,('deck digest',item.filename))
                        need(b'launch_type = LAUNCH_FILE' in body and not re.search(rb'[\\:]|(?i:password|token|license)',body),('unexpected deck',item.filename))
                        patterns(name+'/'+item.filename,body)
                        ok['native_deck_hashes']+=1
            elif s=='.npz':
                with zipfile.ZipFile(p) as f:
                    need(f.testzip() is None,('zip CRC',name))
                    for item in f.infolist():
                        need('/' not in item.filename and item.filename.endswith('.npy'),('unexpected zip member',name,item.filename))
                        with f.open(item) as a:head=a.read(256)
                        need(head.startswith(b'\x93NUMPY') and not re.search(rb"'descr': '[|<>=]?O",head),('object array',name))
                        ok['array_headers']+=1
                ok['npz_verified']+=1
            elif s=='.gz':
                carry=b''
                with gzip.open(p,'rb') as f:
                    for b in iter(lambda:f.read(2**20),b''):
                        patterns(name,carry+b)
                        carry=b[-768:]
                ok['gzip_verified']+=1
            else:
                raw=p.read_bytes()
                patterns(name,raw,s=='.py')
                if s in ('.md','.py','.json','.jsonl','.html'):
                    text=raw.decode('utf-8-sig')
                    if s=='.md':ok['local_links']+=links(name,text,done)
                    elif s=='.py':ast.parse(text,filename=name);ok['python_syntax']+=1
                    elif s=='.json':json.loads(text);ok['json_decoded']+=1
                    elif s=='.jsonl':
                        for r in text.splitlines():
                            if r.strip():json.loads(r)
                ok['nonbinary_checked']+=1
            tally[name.partition('/')[0] if '/' in name else 'root']+=1
        except Exception as e:fail.append([name,str(e)[:130]])
    figures={}
    for prefix in sorted((ROOT/'13_figures').glob('*.png')):
        stem=prefix.stem
        x=[p for p in (prefix.with_suffix('.pdf'),prefix.parent/'data'/(stem+'.csv'),prefix.parent/'data'/(stem+'.csv.gz')) if p.is_file()]
        if len(x)!=2 or x[0].suffix!='.pdf':fail.append([stem,'requires matching PDF and data'])
        figures[int(stem[:2])]=stem
    if done:
        for key in NEED:
            if not (ROOT/key).is_file():fail.append([key,'required'])
        if not set(range(1,20))<=set(figures):fail.append(['figures','missing required figure'])
    print('checks',dict(ok),'failures',len(fail),flush=True)
    for line in fail[:80]:print(line)
    if done:
        need(not fail,'resolve before packaging')
        write(AUDIT,dict(checks=dict(ok),file_counts_excluding_packaging_metadata=dict(tally),figures=figures,issues=fail,
            scope='Structure, relative links, suffix and size policy, selected path and secret patterns, compressed streams, script parsing. Scientific audits are separate.'))
    return fail


def seal():
    audit(True)
    base=load('00_baseline_audit/baseline.json')
    native=load('evidence/native_inventory.json')
    aux=load('evidence/auxiliary_inventory.json')
    gate=load('09_board_evaluation/optical_gate.json')
    db=load(DB+'/release.json')
    need(native['final_snapshot'] and native['full_hash_readback'] and not native['hash_issues'] and not native['unsealed'],'native file inventory')
    need(aux['final_snapshot'] and not aux['changed_during_read'],'auxiliary file inventory')
    for root,ref in [(ROOT,gate['sha256']),(ROOT/DB,db['sha256']),(ROOT,db['sources'])]:
        for n,h in ref.items():need(digest(root/n)==h,('release input changed',n))
    for receipt in ('acceptance','figure_replay'):
        for rel,h in load('evidence/audit/'+receipt+'.json')['inputs'].items():
            need(digest(ROOT/rel)==h,('changed proof input',receipt,rel))
    a=load('evidence/audit/local_readback.json')
    need(a['script_sha256']==digest(ROOT/'scripts/verify_local.py'),'readback program')
    need(a['full_readback'] and a['issues']==0 and a['unique_paths']==a['sha256_checked']==206414,
         'full readback of retained original files')
    for key,v in a['inventories'].items():
        need(digest(ROOT/'evidence'/key)==v['index_sha256'],('local inventory changed',key))
    data={rel:dict(bytes=p.stat().st_size,sha256=digest(p)) for rel,p in entries()}
    write(INDEX,dict(package=ROOT.name,base_commit=base['git_commit'],repository='https://github.com/lihaolun201003/1217-report-materials',
        encoding='UTF-8, CSV may have BOM',paths='relative to this directory, case-sensitive, forward slashes',
        hash='SHA-256 on exact bytes, including line endings',
        exclusions=[INDEX,SUM],inventory_files=['evidence/native_files.csv.gz','evidence/auxiliary_files.csv.gz','evidence/supplemental_inventory.csv'],
        local_data='SP3D relative paths, not in this package. Licensed software must be installed separately.',
        optical_release=db['release_id'],solver_attempts=native['attempts'],mandatory_artifacts=NEED,
        payload_files=len(data),payload_bytes=sum(r['bytes'] for r in data.values()),files=data))
    d={k:r['sha256'] for k,r in data.items()};d[INDEX]=digest(ROOT/INDEX)
    (ROOT/SUM).write_bytes(''.join(f'{d[k]}  {k}\n' for k in sorted(d)).encode('utf-8'))
    return verify()
def verify(git=False):
    d={}
    for row in (ROOT/SUM).read_text(encoding='utf-8').splitlines():
        sha,rel=row.split('  ',1)
        need(rel not in d and re.fullmatch('[0-9a-f]{64}',sha),('sum line',rel))
        d[rel]=sha
    names=dict(entries());names[INDEX]=ROOT/INDEX
    need(set(d)==set(names),('file list differs',sorted(set(d)^set(names))[:10]))
    for rel,p in names.items():need(digest(p)==d[rel],('checksum',rel))
    j=load(INDEX);raw=j['files']
    need(set(raw)==set(d)-{INDEX} and len(raw)==j['payload_files'],'manifest entries')
    total=0
    for rel,r in raw.items():
        need(r['sha256']==d[rel] and r['bytes']==names[rel].stat().st_size,('manifest',rel))
        total+=r['bytes']
    need(total==j['payload_bytes'] and set(j['mandatory_artifacts'])<=set(raw),'manifest totals')
    if git:
        out=subprocess.check_output(['git','-c','core.longpaths=true','ls-files','--stage','-z','--','.'],cwd=ROOT)
        blobs={}
        for x in out.decode('utf-8').split('\0'):
            if x:
                header,name=x.split('\t',1);mode,oid,stage=header.split()
                need(mode in ('100644','100755') and stage=='0',('index entry',name))
                blobs[name]=oid
        names[SUM]=ROOT/SUM
        need(set(blobs)==set(names),('git payload differs',sorted(set(blobs)^set(names))[:20]))
        for name,p in names.items():
            h=digest(p,'sha1' if len(blobs[name])==40 else 'sha256',f'blob {p.stat().st_size}\0'.encode())
            need(h==blobs[name],('blob differs',name))
        print('Git index',len(names),'blobs individually confirmed')
    print('verified',len(d),'SHA-256 entries, payload',total,'bytes')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    gr=p.add_mutually_exclusive_group()
    for k in ['survey','seal','check','staged']:gr.add_argument('--'+k,action='store_true')
    args=p.parse_args()
    if args.survey:raise SystemExit(bool(audit(False)))
    elif args.seal:seal()
    else:verify(args.staged)

