"""Audit the three relative inventories without launching a simulation.

Default: index-only validation. --root PATH additionally hashes every archived
local file. Repeated paths, traversal, missing and changed files are errors.
Nothing under the raw data root is written.
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / 'evidence'
INVENTORIES = ['native_files.csv.gz', 'auxiliary_files.csv.gz', 'supplemental_inventory.csv']


def index():
    known = set()
    meta = {}
    for f in INVENTORIES:
        local = EVIDENCE / f
        total = n = 0
        with (gzip.open if f.endswith('.gz') else open)(local, 'rt', encoding='utf-8-sig', newline='') as stream:
            for row in csv.DictReader(stream):
                key, length, sha = row['path'], int(row['bytes']), row['sha256']
                name = PurePosixPath(key)
                if (not key or name.is_absolute() or '..' in name.parts or name.as_posix()!=key
                        or '\\' in key or ':' in key or key.casefold() in known or length<0
                        or not re.fullmatch('[0-9a-f]{64}', sha)):
                    raise ValueError(('malformed index',f,n+2))
                known.add(key.casefold())
                total += length
                n += 1
                yield f,key,length,sha
        if f != INVENTORIES[-1]:
            header = json.loads((EVIDENCE / (f.split('_')[0]+'_inventory.json')).read_bytes())
            if sum(header['n_files'].values()) != n or sum(header['logical_size_B'].values()) != total:
                raise ValueError('unexpected size of '+f)
        meta[f] = (n,total)
    if len(known)!=206414 or sum(a[1] for a in meta.values())!=126724616265:
        raise ValueError('unexpected union of local inventories')


def file_status(base, item):
    group, key, length, sha = item
    try:
        path = base / key
        if not path.resolve(strict=True).is_relative_to(base):
            return 'external'
        before = path.stat()
        if before.st_size != length:
            return 'size_changed'
        digest = hashlib.sha256()
        with path.open('rb') as stream:
            for buf in iter(lambda:stream.read(1024**2),b''):
                digest.update(buf)
        after = path.stat()
        if (before.st_mtime_ns, before.st_size, before.st_ino) != (after.st_mtime_ns, after.st_size, after.st_ino):
            return 'changed_during_read'
        return 'ok' if digest.hexdigest()==sha else 'hash_changed'
    except FileNotFoundError:
        return 'absent'
    except OSError:
        return 'unreadable'


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root', type=Path, help='optional private raw archive root')
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--record', action='store_true', help='research readback receipt, after complete success only')
    opt = ap.parse_args()
    if not 1<=opt.workers<=12 or opt.record and opt.root is None:
        ap.error('choose 1..12 workers, --record requires --root')
    summary = {f:dict(files=0,logical_bytes=0,index_sha256=hashlib.sha256((EVIDENCE/f).read_bytes()).hexdigest()) for f in INVENTORIES}
    counts = Counter()
    data = list(index())
    for f,key,n,sha in data:
        summary[f]['files'] += 1
        summary[f]['logical_bytes'] += n
    print('inventory union verified',len(data),'relative entries',flush=True)
    if opt.root is not None:
        base = opt.root.resolve(strict=True)
        if not base.is_dir() or base==ROOT or base.is_relative_to(ROOT):
            ap.error('use the separate archive containing the indexed local paths')
        with ThreadPoolExecutor(max_workers=opt.workers) as pool:
            for start in range(0,len(data),512):
                part = data[start:start+512]
                for status,item in zip(pool.map(lambda x:file_status(base,x),part),part):
                    counts[status] += 1
                    if status!='ok' and counts[status]<=20:
                        print(status,item[0],item[1],flush=True)
                if (start+512)%8192==0:
                    print('hashed',start+len(part),dict(counts),flush=True)
        if counts['ok'] != len(data):
            raise RuntimeError(dict(counts))
    out = dict(inventories=summary,unique_paths=len(data),
               logical_bytes=sum(x[2] for x in data),full_readback=opt.root is not None,
               sha256_checked=counts['ok'],issues=sum(v for k,v in counts.items() if k!='ok'),
               script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
               scope='Listed logical file paths only. Local data root and physical storage layout are excluded.')
    print(json.dumps(out,indent=2))
    if opt.record:
        (EVIDENCE/'audit/local_readback.json').write_bytes((json.dumps(out,indent=2)+'\n').encode())


if __name__=='__main__':
    main()
