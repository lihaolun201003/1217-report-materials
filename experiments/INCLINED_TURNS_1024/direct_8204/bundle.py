"""Build a minimal cold-start kit or the complete offline report."""
from pathlib import Path
import hashlib,zipfile,argparse
D=Path(__file__).resolve().parent
E=D.parent

def cold():
    for p in ['board.py','router.cpp','run.py','tangents.py','turns/turns.py','turns/run.py','turns/target.py','bundle.py']:
        yield D/p
    for rel in ['zero_crossing_1024/result/routes_l3d.json','zero_crossing_1024/certify.py','zero_crossing_1024/paths.py',
                'ten_ideas_1024/ramp/ramp.py','ten_ideas_1024/corridor/bands.cpp',
                'optimize_1024/search.cpp','optimize_1024/chain.cpp','optimize_1024/proof/corner.py',
                'optimize_1024/master/solve.py','optimize_1024/merge/merge.py','optimize_1024/merge/kernel.py',
                'optimize_1024/merge/bend.py','optimize_1024/finish/catalogue.py',
                'optimize_1024/finish/check_finish.py','optimize_1024/finish/select_moves.py',
                'elegant_3d_1024/spatial/skew.py','elegant_3d_1024/spatial/audit.py',
                'elegant_3d_1024/spatial/search.py','elegant_3d_1024/spatial/ablation.py']:
        yield E/rel

def report():
    for item in ['README.md','figure.py','comparison.py','results.csv','route.png','summary.png','requirements.txt',
                 'evidence.py','audit.json','bends.csv']:
        yield D/item
    for group in ['A','B','C','B80']:
        for p in sorted((D/'study'/group).rglob('*')):
            if p.is_file() and p.suffix in ['.json','.csv','.log','.txt']:
                yield p

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('file',type=Path)
    parser.add_argument('--cold',action='store_true')
    a=parser.parse_args()
    lines=[]
    with zipfile.ZipFile(a.file,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for f in list(cold())+([] if a.cold else list(report())):
            name='experiments/'+f.relative_to(E).as_posix()
            z.write(f,name)
            lines.append(hashlib.sha256(f.read_bytes()).hexdigest()+'  '+name)
        z.writestr('SHA256SUMS.txt','\n'.join(lines)+'\n')
    print(a.file,len(lines),a.file.stat().st_size)
