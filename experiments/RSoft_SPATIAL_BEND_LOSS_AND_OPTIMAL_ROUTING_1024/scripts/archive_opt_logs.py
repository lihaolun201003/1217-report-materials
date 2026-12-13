"""Retain local optimizer logs with exact bytes, publish relative tracebacks.
Supplement the earlier auxiliary snapshot with the separate R4 outputs.
"""
from common import *
import gzip

def sanitize():
    out=[];dest=S/'opt_log_raw'
    for f in sorted((ROOT/'11_loss_aware_milp/logs').glob('*.log')):
        b=f.read_bytes()
        path=dest/f.name
        root=str(ROOT).encode()
        if root not in b and not path.exists():continue
        if not path.exists():
            dest.mkdir(parents=True,exist_ok=True)
            with path.open('xb') as fp:fp.write(b)
        orig=path.read_bytes()
        assert len(orig)>0 and root in orig
        safe=orig
        count=0
        # Exceptions escape backslashes inside repr(path). Handle both formats
        # and Python's own installation path as well as the experiment path.
        for prefix,label in ((root,b'<EXPERIMENT>'),(str(Path.home()).encode(),b'<HOME>')):
            for pat in dict.fromkeys([prefix.replace(b'\\',b'\\\\'),prefix]):
                count+=safe.count(pat)
                safe=safe.replace(pat,label)
        assert b in (orig,safe,orig.replace(root,b'<EXPERIMENT>'))
        if safe!=b:f.write_bytes(safe)
        assert f.read_bytes()==safe
        out.append(dict(local_record=path.relative_to(S).as_posix(),local_sha256=sha(orig),
            published=f.relative_to(ROOT).as_posix(),published_sha256=sha(safe),replaced_paths=count,
            policy='replace absolute experiment and home paths in tracebacks'))
    assert out
    cwrite(ROOT/'evidence/relative_opt_logs.csv',out)
    print('tracebacks',len(out),'paths',sum(r['replaced_paths'] for r in out))
    return out

def supplemental(out):
    pairs={r['local_record']:r['local_sha256'] for r in out}
    for p in (S/'tmp/R4').rglob('*'):
        if p.is_file():
            assert not p.is_symlink() and p.resolve().is_relative_to(S.resolve())
            pairs[p.relative_to(S).as_posix()]=sha(p)
    with gzip.open(ROOT/'evidence/auxiliary_files.csv.gz','rt',encoding='utf-8-sig',newline='') as stream:
        for r in csv.DictReader(stream):
            if r['path'] in pairs:
                assert pairs.pop(r['path'])==r['sha256']
    result=[]
    for name,h in sorted(pairs.items()):
        assert name.startswith(('opt_log_raw/','tmp/R4/')) and sha(S/name)==h
        result.append(dict(path=name,bytes=(S/name).stat().st_size,sha256=h,
                     description='R4 non-optical records additional to auxiliary snapshot'))
    cwrite(ROOT/'evidence/supplemental_inventory.csv',result,cols=['path','bytes','sha256','description'])
    print('additional local records',len(result))

if __name__=='__main__':supplemental(sanitize())
