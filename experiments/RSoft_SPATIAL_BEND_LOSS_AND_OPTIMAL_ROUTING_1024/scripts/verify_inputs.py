"""Read-only replay of the complete 11-tree baseline. Standard library only.

Check both the canonical Git bytes and the working files. On a different
checkout four historical Markdown files can use LF instead of CRLF.
"""
from pathlib import Path,PurePosixPath
import os,subprocess,hashlib,json,csv,sys,argparse
ROOT=Path(__file__).resolve().parents[1]
TOP=ROOT.parent.parent
A=ROOT/'00_baseline_audit'
FROZEN='c37f8409a7f8e0e10df1ace85540351eb6646eff'
def blob(b):
    return hashlib.sha1(('blob %d\0'%len(b)).encode()+b).hexdigest()
def filekey(s):
    if not s.startswith('experiments/') or '..' in PurePosixPath(s).parts or '\\' in s:raise ValueError(s)
    p=TOP/s
    return Path('\\\\?\\'+str(p)) if os.name=='nt' else p
def replay(history=False,strict=False):
    base=json.loads((A/'baseline.json').read_text(encoding='utf-8-sig'))
    with (A/'file_index.csv').open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
    if len(rows)!=base['file_count'] or len(rows)!=21790 or len(base['per_tree'])!=11 or base['git_commit']!=FROZEN:
        raise ValueError('Unexpected input manifest')
    mapping={r['file']:(r['git_blob'],int(r['git_bytes'])) for r in rows}
    if len(mapping)!=len(rows):raise ValueError('Duplicate input path')
    if history:
        buf=subprocess.check_output(['git','ls-tree','-rlz',FROZEN,'--',*['experiments/'+t for t in base['per_tree']]],cwd=TOP)
        found={}
        for row in buf.split(b'\0'):
            if not row:continue
            meta,p=row.decode('utf-8').split('\t',1)
            _,kind,h,n=meta.split()
            if kind!='blob':raise ValueError(p)
            found[p]=(h,int(n))
        if mapping!=found:raise ValueError('Baseline paths, sizes or Git blob IDs changed.')
    bad=[];diff=[];translated=[]
    for r in rows:
        rel=r['file'];p=filekey(rel)
        if not p.is_file() or p.is_symlink():
            bad.append(rel);continue
        b=p.read_bytes()
        if hashlib.sha256(b).hexdigest()!=r['sha256'] or len(b)!=int(r['bytes']):
            if strict or not rel.endswith('.md') or int(r['bytes'])==int(r['git_bytes']) or hashlib.sha256(b.replace(b'\n',b'\r\n')).hexdigest()!=r['sha256']:
                bad.append(rel);continue
            diff.append(rel)
        if len(b)!=int(r['git_bytes']):
            if not rel.endswith('.md'):
                bad.append(rel);continue
            b=b.replace(b'\r\n',b'\n');translated.append(rel)
        if (blob(b),len(b))!=mapping[rel]:bad.append(rel)
    if bad:raise ValueError(('Historical content mismatch',len(bad),bad[:16]))
    n=sum(int(x['bytes']) for x in rows)
    if n!=base['worktree_bytes']:raise ValueError('Byte total')
    return dict(baseline=FROZEN,files=len(rows),trees=len(base['per_tree']),working_set_bytes=n,
         working_set_canonicalized=diff,git_LF_worktree_CRLF=translated,git_blob_identities=len(rows),
         git_ls_tree_checked=history,index_sha256=hashlib.sha256((A/'file_index.csv').read_bytes()).hexdigest())
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--git',action='store_true',help='also check the frozen Git tree (requires commit history)')
    ap.add_argument('--strict',action='store_true',help='require byte-identical worktree CRLF output for the four reports')
    ap.add_argument('--record',action='store_true',help='write the research audit in a compatible working tree')
    q=ap.parse_args()
    r=replay(q.git,q.strict)
    print(json.dumps(r,ensure_ascii=False,indent=2))
    if q.record:
        if not q.git or not q.strict:raise ValueError('--record requires --strict and --git')
        dest=ROOT/'evidence/audit/baseline_readback.json'
        dest.parent.mkdir(exist_ok=True,parents=True)
        dest.write_text(json.dumps(r,ensure_ascii=False,indent=2)+'\n',encoding='utf-8',newline='\n')
