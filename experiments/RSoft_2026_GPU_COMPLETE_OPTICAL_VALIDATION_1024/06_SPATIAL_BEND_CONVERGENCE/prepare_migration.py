"""Materialise exact copies of archived 2020.03 input sets. No solver is run here."""
from pathlib import Path
import hashlib, json, shutil, csv
P=Path(__file__).resolve().parent
R=P.parent
V=Path.home()/'HISTORICAL_ROOT/1217-report-materials/experiments/RSoft_SPATIAL_BEND_LOSS_AND_OPTIMAL_ROUTING_1024'
S=Path.home()/'sp3d_1212'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(1<<20),b''):h.update(chunk)
    return h.hexdigest()
def queue(p,specs):
    content=''.join(json.dumps(x,ensure_ascii=False,separators=(',',':'))+'\n' for x in specs)
    if p.exists():assert p.read_text(encoding='utf-8')==content,p
    else:
        t=p.with_suffix('.tmp')
        t.write_text(content,encoding='utf-8',newline='\n')
        t.replace(p)
def prepare():
    specs=[]
    with (V/'native_simulation_ledger.csv').open(encoding='utf-8-sig',newline='') as f:
        hist={x['attempt_dir']:x for x in csv.DictReader(f) if x['launcher_success']=='True'}
    for name,raw,pri,ram in [
        ('even','launch_verify/dict',9,85),('odd','launch_verify/dict_odd',9,85),
        ('P2C','beam_mode/P2/C',10,85),('P2F','beam_mode/P2/F',10,105),
        ('V50A','lab/V50_straight',11,110),('V50D','lab/V50_bend',11,175)]:
        [src]=[q.parent for q in (S/raw).glob('*/*/execution.json') if q.parent.relative_to(S).as_posix() in hist]
        old=json.loads((src/'execution.json').read_text())
        rel=src.relative_to(S).as_posix()
        assert old['success'] and not old.get('auxiliary_sha256')
        assert old['solver_sha256']==hist[rel]['solver_sha256']
        assert sha(src/'execution.json')==hist[rel]['execution_sha256']
        folder=P/'jobs'/('v_'+name)
        folder.mkdir(parents=True,exist_ok=True)
        for fname,digest in dict(old['basis_sha256'],**{'design.ind':old['design_sha256']}).items():
            assert sha(src/fname)==digest
            if not (folder/fname).exists():shutil.copyfile(src/fname,folder/fname)
            assert sha(folder/fname)==digest
        for fname in ['out.mon','out.fld']:
            assert sha(src/fname)==old['outputs'][fname]
        if not (folder/'archive.json').exists():
            (folder/'archive.json').write_text(json.dumps(dict(raw=rel,version='2020.03',execution=old),indent=2)+'\n',encoding='utf-8')
        specs.append(dict(id='bpm_v_'+name,lane='cpu',cmd=['bsimw32.exe',*old['args']],cwd=folder.relative_to(R).as_posix(),expects=['out.mon','out.fld'],priority=pri,ram=ram,threads=1,timeout=1800,deps=[]))
    queue(P/'00_migration.queue.jsonl',specs)
if __name__=='__main__':prepare()
