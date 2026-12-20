"""One F-tier matched BeamPROP check per new decisive G4 location.
Eligibility is driven by the frozen independent results, not a parameter search."""
from sources import *
from cpu_checks import execute,RUN,P8,ENV,BIN
from concurrent.futures import ThreadPoolExecutor
import argparse
def choose():
    t=pd.DataFrame(obj(CACHE/'g4_projection/projected.json')['rows'])
    v=t[t.screen]
    # The two leading distinct pairs, plus the largest source of the peak
    # destination. #581 already has two resolution checks and is not relaunched.
    w=v.groupby('receiver').power.sum().idxmax()
    a=pd.concat([v.nlargest(2,'power'),v[v.receiver==w].nlargest(1,'power')]).drop_duplicates(subset=['event'])
    return [(int(r.event),int(r.source),int(r.receiver)) for r in a.itertuples() if r.event!=581]
def create():
    sys.path.insert(0,str(P8))
    import p8_single as p8
    items=[]
    for ev,s,r in choose():
        label='G4_%d_F'%ev
        p8.CANDIDATES['xt_local']=('G4',ev,s)
        m=p8.description('xt_local',dx=.175,dz=.175)
        require(not m['split'] and m['alignment']==1 and m['neighbor']==r and m['physical'],'direction')
        for live in [False,True]:
            d=RUN/(label+('_on' if live else '_off'));d.mkdir(exist_ok=True)
            book={}
            for name in ('p8_single.py','p8_geometry.py'):tracked(P8/name,book)
            template=obj(P8/'jobs/sb_f1/experiment.json')
            deck=p8.single_deck(m,live)
            if isinstance(deck,str):deck=deck.encode('ascii')
            files={n:tracked(P8/'jobs/sb_f1'/n,book,v) for n,v in template['inputs'].items() if n.startswith('basis')}
            require(b'launch_file = basis0.dat' in deck and len(files)==3,'launch')
            files['design.ind']=deck
            files['meta.json']=json.dumps(dict(m,pair=live,variant='f'),ensure_ascii=False,indent=2).encode()
            for name,b in files.items():
                if not (d/name).is_file():atomic(d/name,b)
                else:require(sha((d/name).read_bytes())==sha(b),'input consistency')
            items.append((d,dict(label=label,live=live,reference='G4 geometry #'+str(ev),prev=book,inputs={f:sha(b) for f,b in files.items()},
                argv=[str(BIN/'bsimw32.exe')]+template['arguments'],solver='BeamPROP',requires=['out.mon','out.fld'])))
    return items
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--run',action='store_true');args=parser.parse_args()
    jobs=create()
    print(choose(),flush=True)
    if args.run:
        with ThreadPoolExecutor(max_workers=2) as pool:list(pool.map(execute,jobs))

