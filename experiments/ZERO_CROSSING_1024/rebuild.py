"""Rebuild a solver input or replay a recorded motion file without overwriting the originals."""
from pathlib import Path
import argparse,json,subprocess
import geometry as geo
H=geo.HOME
DATA={
    'epsilon':(None,160,'search','3774 0.296 540 6 .007 .026 .024'),
    's1':('runs/epsilon',224,'seed','1144 0.251 560 33 .006 .014 .035 0'),
    's2':('runs/epsilon',224,'seed','8854 0.286 600 35 .003 .008 .016 4'),
    'p2':('runs/s2c',338,'pivot','684 0.287 495 6 .012 .013 .043 3'),
    'p4':('runs/s2c',338,'pivot','1990 0.272 495 5 .005 .003 .013 2'),
    'f1':('runs/s2',256,'pivot','4668 0.172 180 4 .003 .009 .007 2'),
    'f2':('runs/s2',256,'search','4141 0.285 420 7 .002 .006 .028'),
    'h1':('runs/f2',290,'search','316 0.254 470 6 .008 .012 .021'),
    'h2':('runs/f2',290,'pivot','1619 0.286 410 4 .004 .003 .012 2'),
    'x1':('master/core',260,'search','926 0.288 430 6 .009 .008 .015'),
    'x2':('master/core',260,'pivot','891 0.238 290 4 .005 .009 .007 2'),
    'u1':('master/hybrid',280,'search','541 0.291 390 6 .004 .012 .021'),
    'u2':('master/hybrid',280,'pivot','718 0.264 306 5 .003 .014 .014 2'),
    'u3':('master/hybrid',280,'search','1501 0.23 305 6 .012 .008 .013'),
}
def replay(name,exe):
    original=H/'runs'/name
    source=geo.read(original/'validation.json')['source_sha256']
    candidates=[geo.BASE]+[H/sub for sub in ('runs/epsilon','runs/s2c','runs/s1c','runs/s2','runs/f2','master/core','master/hybrid')]
    parent=next(d for d in candidates if geo.archive(d).is_file() and geo.sha(geo.archive(d))==source)
    if not exe:
        geo.render(parent,original,True)
        return
    sub,size,unit,params=DATA[name]
    geo.require(parent==(H/sub if sub else geo.BASE),'parent')
    trial=H/'work'/('trial_'+name)
    trial.mkdir(parents=True,exist_ok=False)
    (trial/'work').mkdir()
    with (trial/'work/locks.in').open('w') as f:
        routes=geo.read(H/'proof/direct.json')['routes']
        print(len(routes),file=f)
        for r in routes:
            print(r['route_id'],file=f)
            geo.send(f,r['parts'][0]['primitives'])
    geo.prepare(parent,trial/'input.txt',size)
    print('Running',unit+'.cpp',params,flush=True)
    with (trial/'input.txt').open('rb') as inp,(trial/'run.log').open('w') as out:
        subprocess.run([str(exe.resolve()),'.',*params.split()],stdin=inp,stdout=out,cwd=trial,check=True)
    geo.render(parent,trial)
    print('Identical schedule',geo.sha(trial/'moves.txt')==geo.sha(original/'moves.txt'))
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('name')
    p.add_argument('--exe',type=Path)
    a=p.parse_args()
    replay(a.name,a.exe)
