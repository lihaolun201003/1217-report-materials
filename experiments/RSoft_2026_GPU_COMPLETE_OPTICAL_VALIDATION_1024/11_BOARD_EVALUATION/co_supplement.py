"""2026 signed real co-propagating cross sections. Solver execution goes only through the shared dispatcher."""
from board_base import *
from xt_native import fullvector,attrs
SITES=JOB/'sections/events.csv'
CASES=[('coAXW','G4',610,612,.35,28.,1300,15.55),
       ('co312M','Z1778',312,324,.25,21.,1510,18.75),
       ('co312MW','Z1778',312,324,.25,28.,1760,18.75),
       ('co312W','Z1778',312,324,.35,28.,1240,18.75)]
def build(group,plan):
    tasks=[];post=[];rows=cread(SITES)
    for name,board,a,b,grid,pad,mem,priority in plan:
        r,=[t for t in rows if t['board']==board and int(t['source'])==a and int(t['receiver'])==b]
        assert (a==610 or r['priority_pair']=='True') and r['sense']=='co' and r['compatible']=='True'
        dx=float(r['dx_um']);dy=round(float(r['dy_um']),10);length=float(r['length_um'])
        assert abs(dy)==50 and abs(length-{610:108750,312:5750}[a])<1.e-7
        if a==610:assert dx==0. and dy==50.
        else:assert abs(dx+2.5110459965169696)<1.e-7 and dy==-50.
        d=JOB/name;d.mkdir(exist_ok=True,parents=True)
        src=fullvector(dx,dy,grid,pad,2).decode().replace('fem_nev = 8','fem_nev = 12').replace('fem_nev_output = 8','fem_nev_output = 12')
        content=(attrs(dict(fem_float=0,neff_tol=1.e-11))+'\n'+src).encode('ascii')
        assert b'fem_nev = 12' in content and b'fem_nev_output = 12' in content
        record=dict(board=board,source=a,receiver=b,event=int(r['event']),dx_um=dx,dy_um=dy,
           gap_um=float(r['gap_um']),length_um=length,grid_um=grid,pad_um=pad,source_s_mm=r['source_entry_mm'],
           receiver_s_mm=r['receiver_entry_mm'],source_geometry=r['source_hash'],receiver_geometry=r['receiver_hash'],
           source_table_sha256=sha(SITES),solver='2026 FemSIM vector=2 double 12 modes',reference='common straight only',
           design_sha256=sha(content),evidence='section modes plus separately calculated scalar launch and tail')
        p=d/'design.ind'
        if p.is_file():assert p.read_bytes()==content and jread(d/'meta.json')==record
        else:p.write_bytes(content);jwrite(d/'meta.json',record)
        checks=['out.nef']+[f'out_{q}.m{k:02d}' for k in range(12) for q in ('ex','ey','ez','hx','hy','hz','sz')]
        tasks.append((name,'',[],checks,dict(lane='cpu',group='femsim_oh',limit=1,priority=priority,threads=1,
              ram=mem,timeout=18000,deps=['board_sections'],cmd=['femsim.exe','-hide','design.ind','prefix=out','wait=0','num_threads=1'])))
        post.append(('apply_'+name,'co_supplement.py',['apply',name],['modes.csv','diagnostics.csv','hybrid.csv','operators.npz','sections.csv','checks.json'],
                   dict(lane='post',priority=9.3,ram=605,deps=['board_'+name,'board_transfer28'])))
    print(feed(group,tasks),feed(group+'_post',post))
if __name__=='__main__':
    if sys.argv[1]=='build':
        build('co_supplement_2026',CASES)
    elif sys.argv[1]=='apply':
        import fem_sections as fs
        fs.EXT=JOB
        fs.main(sys.argv[2:])
