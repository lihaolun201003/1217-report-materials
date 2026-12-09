"""Collect the baseline run contracts and the workspace's historical experiment index."""
from study import *
import shutil,subprocess
from four_side_1024.fanout1024 import common as C
from collections import defaultdict
def main():
    records=[]
    for r in evidence():
        root=OLD if r['repository']=='1130' else REPO
        dirs=list(dict.fromkeys([(root/r['routes_source']).parent,(root/r['count_source']).parent]))
        dst=geom_path(r['scheme']).parent/'original_contract'
        dst.mkdir(exist_ok=True)
        for folder in dirs:
            if not folder.exists():continue
            for f in folder.iterdir():
                if not f.is_file() or f.name=='routes_l3d.json' or f.suffix.lower() not in ('.json','.csv','.md') or f.stat().st_size>8_000_000:continue
                if f.name.endswith('_events.csv') or 'sweep' in f.name:continue
                to=dst/f.name
                if to.exists() and sha(to)!=sha(f):to=dst/(folder.name+'_'+f.name)
                shutil.copyfile(f,to)
                records.append(dict(scheme=r['scheme'],path=str(f),archive=str(to.relative_to(ROOT)),sha256=sha(to)))
    aux=ROOT/'00_baseline_audit/port_inputs'
    aux.mkdir(exist_ok=True)
    for name in ['V4_ROUTES_JSON','INPUT_CONNECTIVITY_CSV','INPUT_CONNECTIVITY_JSON']:
        p=getattr(C,name,None)
        if p and p.is_file():
            shutil.copyfile(p,aux/p.name)
            records.append(dict(scheme='all',path=str(p),archive=str((aux/p.name).relative_to(ROOT)),sha256=sha(p)))
    ports=C.endpoints()
    save(aux/'resolved_ports.json',ports)
    table(ROOT/'00_baseline_audit/contract_sha256.csv',records)
    names=subprocess.check_output(['rg','--files','--hidden','-g','!.git','-g','!.venv','-g','!node_modules','-g','!__pycache__','-g','!uvcache','-g','!LOSS_AWARE_NATIVE_3D_ROUTING_1024'],cwd=PROJECT)
    terms=('1024','rsoft','anneal','validator','reheight','g4','g5','g6','g7','multiarc','multi_arc','chord','optical_model','native3d')
    with gzip.open(ROOT/'00_baseline_audit/local_relevant_files.txt.gz','wt',encoding='utf8') as f:
        for name in names.decode('utf8','replace').splitlines():
            if any(term in name.lower() for term in terms):f.write(name+'\n')
if __name__=='__main__':main()

