"""Ordered, bounded, thread-parallel disk verification for immutable inputs.

The digest map lives for one invocation, only for linked regular files.
Neither archives nor the solver's output claims serve as a readback cache.
"""
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from threading import Lock
import hashlib,os,stat
def stamp(s):
    return s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns
def stream(requests,threads=4):
    assert 1<=threads<=12
    same={};lock=Lock()
    def digest(arg):
        p,h=arg
        st=p.stat()
        if not stat.S_ISREG(st.st_mode) or p.is_symlink():raise ValueError(('unsupported input',p.name))
        if h is not None:return p,st.st_size,h,False
        ident=stamp(st);tag=None
        cache=bool(st.st_ino and st.st_nlink>1)
        if cache:
            with lock:tag=same.get(ident)
        if tag is None:
            sha=hashlib.sha256()
            with p.open('rb') as f:
                for z in iter(lambda:f.read(1024**2),b''):sha.update(z)
            tag=sha.hexdigest()
        changed=stamp(p.stat())!=ident
        if cache and not changed:
            with lock:changed=same.setdefault(ident,tag)!=tag
        return p,st.st_size,tag,changed
    waiting=deque()
    with ThreadPoolExecutor(max_workers=threads,thread_name_prefix='hash') as pool:
        for pair in requests:
            waiting.append(pool.submit(digest,pair))
            if len(waiting)>=threads*12:yield waiting.popleft().result()
        while waiting:yield waiting.popleft().result()

def check():
    import tempfile
    from pathlib import Path
    with tempfile.TemporaryDirectory() as z:
        p=Path(z)
        jobs=[];expect=[]
        for k in range(90):
            target=p/f'{k}.dat'
            size=k**3
            b=hashlib.shake_256(str(k).encode()).digest(size)
            target.write_bytes(b)
            if k%6==0:
                hard=p/f'same_{k}.dat';os.link(target,hard)
                jobs.append((hard,None));expect.append((hard,size,hashlib.sha256(b).hexdigest(),False))
            jobs.append((target,None));expect.append((target,size,hashlib.sha256(b).hexdigest(),False))
        for n in [1,4,8]:
            assert list(stream(jobs,n))==expect
        print('digest readback test',len(jobs),'files in 1/4/8 thread runs')
if __name__=='__main__':check()
