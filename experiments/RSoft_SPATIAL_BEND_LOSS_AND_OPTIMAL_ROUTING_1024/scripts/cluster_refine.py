"""Independent extension after observing signed residuals of the 181 pairs.
Resolve all remaining M-only |dB|>0.005 cells, then test the opposing peaks
on route 699. This file does not mutate the initial selection."""
from cluster_check import *
from interaction_modes import experiment
from collections import Counter
H=S/'junction4/cluster_refine'
Q=S/'queues/cluster_refine'
def key(r):return r['board'],int(r['source']),int(r['first']),int(r['second'])
def selection():
    samples=set();fine=set()
    for src in ('paired_controls','tail_controls'):
        for r in cread(OUT/(src+'.csv')):
            if float(r['extra_um'])!=0.:continue
            if r['tier']=='M' and max(abs(float(r[s+'_nonadditive_db'])) for s in SCOPES)>.005:samples.add(key(r))
            if r['tier'] in ['F','U']:fine.add(key(r))
    extra=sorted(samples-fine)
    assert len(extra)==7
    jobs=[('quartet',k,'F',0.) for k in extra]
    for k in [('G4',699,535,542),('variable_radius',699,366,369)]:
        jobs.extend([('quartet',k,t,e) for t,e in [('W',0.),('F',30.),('U',0.)]])
        if k[0]=='variable_radius':jobs.append(('split',k,'F',0.))
    jobs+=[('quartet',('G4',432,341,347),'U',0.)]
    events={(r['board'],int(r['source']),int(r['event'])):r for r in read_positions()}
    data=[]
    for what,k,t,e in jobs:
        a=events[k[:2]+(k[2],)];b=events[k[:2]+(k[3],)]
        d=1000*(float(b['primary_station_mm'])-float(a['primary_station_mm']))
        assert 0.<d<2000 and a['primary_first']==b['primary_last']
        if k[1]==699:assert a['neighbor']=='15' and b['neighbor']=='16'
        data.append((what,(a,b,d),t,e))
    return data
def run(check):
    for p in (H,Q):p.mkdir(parents=True,exist_ok=True)
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    tasks=selection()
    digest=uid([sha(__file__),*[sha(Path(__file__).with_name(x+'.py')) for x in ['junction_sensitivity','cluster_check','interaction_modes']],tasks])
    jwrite(Q/'plan.json',dict(sha=digest,jobs=tasks),None)
    results=[];seen={};splits=[];ph=[]
    for num,(what,group,t,e) in enumerate(tasks):
        a,b,d=group
        name='_'.join([what,a['board'],a['source'],a['event'],b['event'],t,str(int(e))])
        p=H/(name+'.json')
        if not p.exists() and check:raise FileNotFoundError(name)
        if not p.exists():
            jwrite(Q/'checkpoint.json',dict(utc=utc(),completed=num,total=len(tasks),active=[name],failed=[]))
            while True:
                mem=psutil.virtual_memory().available/2**30;cpu=psutil.cpu_percent(interval=.5);disk=shutil.disk_usage(S).free/2**30
                with (Q/'resource.csv').open('a',newline='') as f:csv.writer(f).writerow([utc(),cpu,mem,disk,name])
                if cpu<89 and mem>(2.17 if t=='U' else 1.7) and disk>20 and not (Q/'pause').exists():break
                time.sleep(16)
            tic=time.monotonic()
            if what=='split':
                obs,x=experiment(a,b,t)
                # The earlier driver has a literal G4 metadata field. The
                # numerical kernel uses only the passed geometry. Restore label.
                for r in [*obs,*x]:r['board']=a['board']
                assert abs(obs[1]['separation_um']-d)<1e-9
                result=dict(cuts=obs,trace=x)
            else:result=solve(group,t,e)
            jwrite(p,dict(utc=utc(),elapsed=time.monotonic()-tic,hash=digest,result=result),None)
        m=jread(p);assert m['hash']==digest
        r=m['result']
        if what=='split':
            direct=seen[(a['board'],a['source'],a['event'],b['event'],t,0.)]
            err=max(abs(q['nonadditive_db']-direct) for q in r['cuts'])
            assert err<1.e-9
            splits.extend(r['cuts']);ph.extend(r['trace'])
            print(utc(),name,round(m['elapsed'],2),'replay',err,flush=True)
        else:
            assert (r['board'],r['source'],r['first'],r['second'],r['tier'],r['extra_um'])==(a['board'],a['source'],a['event'],b['event'],t,e)
            seen[a['board'],a['source'],a['event'],b['event'],t,e]=r['fund_nonadditive_db']
            results.append(r)
            print(utc(),name,round(m['elapsed'],2),np.round([r['fund_nonadditive_db'],r['guided_nonadditive_db']],7),flush=True)
    assert len(results)==14 and len(splits)==3 and len(ph)==301
    cwrite(OUT/'additional_controls.csv',results)
    cwrite(OUT/'alternate_cuts.csv',splits)
    cwrite(OUT/'alternate_stress.csv',ph)
    jwrite(Q/'checkpoint.json',dict(utc=utc(),completed=len(tasks),total=len(tasks),active=[],failed=[]))
if __name__=='__main__':run('--run' not in sys.argv)

