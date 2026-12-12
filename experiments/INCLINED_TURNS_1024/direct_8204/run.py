"""Cold-start 1024-route experiment. Only one geometric input is required."""
import argparse,os,sys,shutil,subprocess,tempfile
from pathlib import Path
import board as b

ROOT=Path(__file__).resolve().parent
PRESETS={'A':(8854,.286),'B':(1144,.251),'C':(261,.272)}
BANK=92

def compile_router(build,cxx):
    if cxx is None:
        cxx=os.environ.get('CXX') or shutil.which('zig')
        if not cxx:
            try:
                import ziglang
                cxx=str(Path(ziglang.__file__).parent/('zig.exe' if os.name=='nt' else 'zig'))
            except ImportError:
                cxx=shutil.which('clang++') or shutil.which('g++')
    if not cxx:raise SystemExit('Install ziglang==0.13.0 or pass --compiler.')
    tool=shutil.which(cxx) or str(Path(cxx).resolve())
    exe=build/('router.exe' if os.name=='nt' else 'router')
    cmd=[tool]+(['c++'] if Path(tool).stem.lower()=='zig' else [])
    subprocess.run(cmd+['-std=c++17','-O3','-DNDEBUG',str(ROOT/'router.cpp'),'-o',str(exe)],cwd=build,check=True)
    return exe

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--input',type=Path,default=b.BASE)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--preset',choices=PRESETS,default='A')
    ap.add_argument('--stop',type=int,default=2200,help='stop planar search at this many lifts, 0 runs the full schedule')
    ap.add_argument('--limit',type=int,default=2177,help='lift limit for the minimum-turn solution')
    ap.add_argument('--compiler',help='C++ compiler or Zig executable')
    ap.add_argument('--verify',action='store_true',help='replay and audit the saved decisions, without compiling')
    a=ap.parse_args()
    src=a.input.resolve()
    out=a.out.resolve()
    planar=out/'planar'
    if a.verify:
        cfg=b.read(out/'settings.json')
        b.require(b.sha(src)==cfg['source_sha256'],'input hash')
        _,v,_=b.initial(src,b.native(src),BANK)
        b.require(b.read(out/'baseline.json')==v,'input report')
    else:
        if out.exists() and any(out.iterdir()):ap.error('Use an empty directory for --out, or pass --verify.')
        planar.mkdir(exist_ok=True,parents=True)
        seed,step=PRESETS[a.preset]
        cfg=dict(source_sha256=b.sha(src),bank=BANK,preset=a.preset,seed=seed,step=step,
                 sweeps=80,stop=a.stop,limit=a.limit,attempts=35,fee_z=.003,fee_length=.008,temperature=.016)
        b.write(out/'settings.json',cfg)
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)
            exe=compile_router(path,a.compiler)
            work=path/'work'
            b.prepare(src,work,BANK)
            shutil.copyfile(work/'baseline.json',out/'baseline.json')
            (path/'planar').mkdir()
            args=[str(cfg[k]) for k in ('seed','step','sweeps','attempts','fee_z','fee_length','temperature','stop')]
            with (work/'board.in').open('rb') as f,(out/'routing.log').open('wb') as log:
                subprocess.run([str(exe),'planar',*args],cwd=path,stdin=f,stdout=log,check=True)
            shutil.copyfile(path/'planar/moves.txt',planar/'moves.txt')
    b.render(src,planar,a.verify)
    flag=['--verify'] if a.verify else []
    subprocess.run([sys.executable,'-B',str(ROOT/'turns/run.py'),'--source',str(planar),
                    '--out',str(out/'result'),*flag],check=True)
    subprocess.run([sys.executable,'-B',str(ROOT/'turns/target.py'),str(out),'--limit',str(cfg['limit']),*flag],check=True)
    budget=b.read(out/'budget.json')
    audit=b.read(out/'result/ablation.json')
    print('8204 ->',audit['initial_lifts'],'| straight only:',audit['arms']['control']['lifts'],
          '| all:',audit['arms']['open']['lifts'],'| marginal:',audit['incremental_lifts_saved'],
          '| budget:',budget['solution']['lifts'] if budget['met'] else 'unmet')

if __name__=='__main__':main()
