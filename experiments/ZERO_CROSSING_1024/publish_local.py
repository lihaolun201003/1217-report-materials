"""Relocate an exact master archive to a new local result directory and generate the per-route comparison."""
import sys,os,argparse,shutil,subprocess
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'master'))
from solve import read,write,sha,require
from compare import compare

def assemble(src,out):
    src=src.resolve();out=out.resolve()
    v=read(src/'validation.json')
    proof=read(src/'proof.json')
    require(v['proof_sha256']==sha(src/'proof.json') and v['board_sha256']==sha(src/'routes_ramp.json'),'source')
    out.mkdir(parents=True,exist_ok=False)
    for name in ('routes_ramp.json','routes.csv'):
        shutil.copyfile(src/name,out/name)
    for r in proof['inputs']:
        r['directory']=Path(os.path.relpath((src/r['directory']).resolve(),out)).as_posix()
    write(out/'proof.json',proof)
    v['proof_sha256']=sha(out/'proof.json')
    write(out/'validation.json',v)
    compare(out,False)
    subprocess.run([sys.executable,'-B',str(HERE/'inspect_routes.py'),str(out)],check=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('source',type=Path)
    ap.add_argument('out',type=Path,nargs='?',default=HERE/'result')
    args=ap.parse_args()
    assemble(args.source,args.out)
