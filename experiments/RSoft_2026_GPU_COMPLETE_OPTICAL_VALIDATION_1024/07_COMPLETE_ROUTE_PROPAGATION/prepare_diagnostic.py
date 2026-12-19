"""Short phase metrology, missing pilot arms, and optional route-level grid factor controls."""
from pathlib import Path
import sys
B=Path(__file__).resolve().parent;P=B.parent/'06_SPATIAL_BEND_CONVERGENCE'
sys.path.insert(0,str(P))
from bpm_plan import *
def add(stem,specs):
    # Strictly avoid repeat design files under different campaign labels.
    index=[x for f in list(P.glob('*_index.csv'))+list(B.glob('*_index.csv')) if f.stem!=stem+'_index' for x in cread(f)]
    all0={q['design_sha256']:q for q in index}
    for spc in specs:
        q=jread(R/spc['cwd']/'case.json')
        old=all0.get(q['design_sha256'])
        if old:
            r=jread(R/old['cwd']/'case.json')
            assert q['details'].get('incident_sha256')!=r['details'].get('incident_sha256'),(q['id'],r['id'])
        all0[q['design_sha256']]=dict(cwd=spc['cwd'])
    archive_panel(B,stem,specs)
    src=B/(stem+'.pending.jsonl')
    if src.exists() and '--activate' in sys.argv:src.replace(B/(stem+'.queue.jsonl'))
def beat():
    m=B/'jobs/tail_r118_MM_A_M';source=jread(m/'case.json')
    path=m/'incident.dat';assert sha(path)==source['details']['incident_sha256']
    specs=[]
    for i,t in enumerate(['F','R','F26','C','dz025','Zstep','X','Xp','Xwin','Z','W20','wide','pml5','semiXU','semiYU']):
        # Preserve the entire axial length and the incident field of both existing M and U tests.
        name=source['name'];s=source['sequence'];cfg=dict(CC[t],lead=source['settings']['lead'])
        raw=sj.job(name,s,t,ref=True,options=cfg)
        assert raw['design'].count('launch_file = basis0.dat')==1
        raw['design']=raw['design'].replace('launch_file = basis0.dat','launch_file = incident.dat')
        assert raw['settings']['length_um']==source['settings']['length_um']
        priority=(20.57 if i<3 else 27.42 if i<=9 else 36.52)+.013*i
        item=normal_case(B,'tail',name,t,s,priority,as_ref=True,details=source['details'],raw=raw,addfiles={'incident.dat':path})
        item.update(group='tail118',limit=2)
        specs.append(item)
    add('55_beat',specs)
def pilot():
    sw=jread(SW/'initial.json')|jread(SW/'adaptive.json')
    specs=[];aliases=[]
    for i,(pair,tier) in enumerate([('s63149b2a8702','F'),('s9b520a1faf1f','U'),('s0e047de7e765','U'),('s52b6b5b4c96e','U'),('sb20f687b29c3','F')]):
        for tag in 'EF':
            n=pair+tag;x=sw[n]
            seq=x['sequence'];L=sum(v[0] for v in seq)+200
            ref='bpm_ruler_local_'+tier
            refcase=P/'jobs'/ref[4:]/'case.json'
            if jread(refcase)['settings']['length_um']<L:
                ref='bpm_ruler_common_'+tier
                refcase=P/'jobs'/ref[4:]/'case.json'
            assert L<=jread(refcase)['settings']['length_um']
            original=B/'jobs'/f'other_{n}_{tier}'/'case.json'
            if original.is_file():
                a=jread(original)
                assert a['design_sha256']==digest(frame(n,seq,tier)['design']) and a['reference']==ref
                assert uid(seq)==a['sequence_sha256']
                aliases.append(dict(name=n,tier=tier,pair=pair,family=tag,covered_by=a['id'],design_sha256=a['design_sha256'],
                     duplicate_enqueued=False,source='legacy peak study, same physical pose and settings'))
                continue
            item=normal_case(B,'sweep',n,tier,seq,31.2+i*3.5,refid=ref,details=dict(pair=pair,family=tag,source_sha256=uid(x)))
            specs.append(item)
    assert len(aliases)==2
    cwrite(B/'pilot_alias.csv',aliases)
    add('56_ef_pilot',specs)
def whole():
    old=jread(B/'jobs/whole_Z1778_118_M/case.json');seq=old['sequence'];specs=[]
    for i,tier in enumerate(('R','F26')):
        # An optional independent test of pitch and window contributions to the M to U discrepancy.
        ref=normal_case(B,'ruler','route118',tier,[[150011,0,0]],55.28+i,as_ref=True)
        assert 0<150211-old['settings']['length_um']<1
        dev=normal_case(B,'whole','Z1778_118',tier,seq,55.31+i,refid=ref['id'],details=old['details'])
        for q in (ref,dev):q.update(group='route118_controls',limit=2)
        specs.extend([ref,dev])
    add('57_118_full_grid',specs)
if __name__=='__main__':beat();pilot();whole()
