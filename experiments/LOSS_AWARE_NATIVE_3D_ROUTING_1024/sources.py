"""Stream the three versioned Git trees and archive source dependencies by digest."""
import subprocess, hashlib, zipfile, importlib.metadata
from study import *
def index(label,repo,rev):
    dest=ROOT/'00_baseline_audit'/f'{label}_files.csv.gz'
    listing=subprocess.check_output(['git','-C',str(repo),'ls-tree','-rlz',rev])
    files=[]
    for rec in listing.split(b'\0'):
        if not rec:continue
        meta,path=rec.split(b'\t',1)
        mode,typ,oid,size=meta.split()
        if typ==b'blob':files.append((path.decode(),oid.decode(),int(size)))
    hashes={}; heads=[]
    with subprocess.Popen(['git','-C',str(repo),'cat-file','--batch'],stdin=subprocess.PIPE,stdout=subprocess.PIPE) as proc:
        for path,oid,size in files:
            if oid in hashes:continue
            proc.stdin.write((oid+'\n').encode());proc.stdin.flush()
            header=proc.stdout.readline().split()
            assert int(header[-1])==size
            h=hashlib.sha256()
            remaining=size
            chunks=[]
            textdoc=path.lower().endswith('.md') and size<4_000_000
            while remaining:
                data=proc.stdout.read(min(remaining,1024*1024));remaining-=len(data);h.update(data)
                if textdoc:chunks.append(data)
            assert proc.stdout.read(1)==b'\n'
            hashes[oid]=h.hexdigest()
            if textdoc:
                body=b''.join(chunks).decode('utf-8-sig','replace')
                headings=[line[:250] for line in body.splitlines() if line.startswith('#')]
                heads.append(dict(path=path,headings=headings))
        proc.stdin.close()
    with gzip.open(dest,'wt',encoding='utf-8',newline='') as f:
        writer=csv.writer(f);writer.writerow(['path','git_blob','bytes','sha256'])
        writer.writerows((p,oid,n,hashes[oid]) for p,oid,n in files)
    save(ROOT/'00_baseline_audit'/f'{label}_document_index.json',heads)
def source_pack():
    dirs=[(ROUTER/'four_side_1024','router/four_side_1024'),(VAR/'02_engine','variable/02_engine'),(VAR/'04_validation','variable/04_validation'),(P4,'phase4/scripts'),(ANGLE/'09_curve_fitting','optics/09_curve_fitting'),(ANGLE/'10_optical_database','optics/10_optical_database'),(ANGLE/'11_board_evaluation','optics/11_board_evaluation'),(historical.FROZEN.parent/'api','RSoft_FINAL/api'),(historical.FROZEN.parent/'optical_database','RSoft_FINAL/optical_database')]
    inputs=[]
    with zipfile.ZipFile(ROOT/'01_optical_model/source_snapshot.zip','w',zipfile.ZIP_DEFLATED,compresslevel=5) as archive:
        for directory,label in dirs:
            for p in sorted(directory.rglob('*')):
                if not p.is_file() or '__pycache__' in p.parts:continue
                if not (p.suffix=='.py' or ('optics/' in label and '11_board' not in label and p.suffix in ('.md','.json','.csv')) or label=='RSoft_FINAL/optical_database'): continue
                alias=label+'/'+p.relative_to(directory).as_posix()
                archive.write(p,alias)
                inputs.append(dict(source=str(p),archived_as=alias,sha256=sha(p)))
    table(ROOT/'00_baseline_audit/source_snapshot.csv',inputs)
    manifest=dict(python=sys.version,packages={k:importlib.metadata.version(k) for k in ('numpy','scipy','shapely','psutil','matplotlib')},git={k:subprocess.check_output(['git','-C',str(repo),'rev-parse',rev],text=True).strip() for k,repo,rev in [('1217',REPO,'a1577233'),('1130',OLD,'8c753955'),('1109',PROJECT/'work/11.9-second-report-all-work','833a009b')]},router_revision='local non-Git source, individual SHA256 in source_snapshot.csv',snapshot_sha256=sha(ROOT/'01_optical_model/source_snapshot.zip'))
    save(ROOT/'00_baseline_audit/environment.json',manifest)
if __name__=='__main__':
    for label,repo,rev in [('1217',REPO,'a1577233'),('1130',OLD,'8c753955'),('1109',PROJECT/'work/11.9-second-report-all-work','833a009b')]:
        index(label,repo,rev)
    source_pack()

