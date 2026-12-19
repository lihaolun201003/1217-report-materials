"""Generate FemSIM 2026 decks for the real counter-propagating O2 pair. No direct launch."""
from board_base import *
from xt_native import fullvector,attrs
SITE=JOB/'targets/directed_14.csv'
CASES=[('C',387,.35,21.,890),('M',387,.25,21.,1690),('W',387,.35,28.,1110),('CM',396,.35,21.,890)]
def build(batch,config,hide=True):
    rows=cread(SITE)
    plan=[]
    for name,source,h,pad,mem in config:
        r,=[a for a in rows if a['board']=='O2' and int(a['source'])==source and a['sense']=='counter']
        receiver=int(r['receiver']);dx=float(r['dx_um']);dy=round(float(r['dy_um']),10);L=float(r['length_mm'])*1000
        assert abs(dy)==50 and abs(L-5750)<1e-7 and float(r['angle_deg'])==180.
        assert {source,receiver}=={387,396} and (dy<0)==(source==387)
        assert abs(math.hypot(dx,dy)-float(r['gap_um']))<1e-7
        stub='oh_'+name
        d=JOB/stub;d.mkdir(parents=True,exist_ok=True)
        body=fullvector(dx,dy,h,pad,2).decode().replace('fem_nev = 8','fem_nev = 12').replace('fem_nev_output = 8','fem_nev_output = 12')
        deck=(attrs(dict(fem_float=0,neff_tol=1e-11))+'\n'+body).encode('ascii')
        assert b'fem_nev = 12' in deck and b'fem_nev_output = 12' in deck
        path=d/'design.ind'
        if path.exists():assert path.read_bytes()==deck
        else:path.write_bytes(deck)
        meta=dict(layout='O2',case=name,source=source,other=receiver,dx_um=dx,dy_um=dy,L_um=L,
             grid_um=h,pad_um=pad,gap_um=float(r['gap_um']),source_sha256=r['source_hash'],receiver_sha256=r['receiver_hash'],
             source_direction=json.loads(r['source_tangent']),other_direction=json.loads(r['receiver_tangent']),
             z_local='increasing arclength of source',forward_mapping='toward input of other guide, not output',
             angular_offset_deg=180,solver='FemSIM',precision='double',vector=2,fem_float=0,neff_tol=1e-11,modes=12,
             layout_table_sha256=sha(SITE),design_sha256=sha(deck))
        if (d/'meta.json').exists():assert jread(d/'meta.json')==meta
        else:jwrite(d/'meta.json',meta)
        expected=['out.nef']+[f'out_{pol}.m{i:02d}' for i in range(12) for pol in ('ex','ey','ez','hx','hy','hz','sz')]
        cmd=['femsim.exe']+(['-hide'] if hide else [])+['design.ind','prefix=out','wait=0','num_threads=1']
        plan.append((stub,'',[],expected,dict(priority=14,lane='cpu',ram=mem,cmd=cmd,group='femsim_oh',limit=1,
                        threads=1,timeout=18000,deps=['board_targets'])))
    print('submitted',feed(batch,plan))
if __name__=='__main__':build('counter_native',CASES)
