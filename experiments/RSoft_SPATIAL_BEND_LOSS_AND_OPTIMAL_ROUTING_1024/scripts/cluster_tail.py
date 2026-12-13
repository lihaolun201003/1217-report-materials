"""Pre-defined nonoverlap controls for neighboring historical crossing pairs.
Central intervals span up to 2 mm. This is a deterministic stress panel, not a
random selection or a population correction. No re-injection between crossings.
"""
from common import *
from cluster_check import solve,read_positions,HERE,OUT,SCOPES
from collections import defaultdict,Counter
import bisect,psutil,traceback
HOME=S/'junction4'/'neighbor_tail'
Q=S/'queues/neighbor_tail'
EDGES=[100.,175.,250.,350.,500.,700.,1000.,1500.,2000.]
def ident(pair):return (pair[0]['board'],int(pair[0]['source']),int(pair[0]['event']),int(pair[1]['event']))
def valid(a,b,d):
    if len({r['primary_'+k] for r in (a,b) for k in ('first','last')})>1:return 'primary_junction'
    assert len({r['k1_'+k] for r in (a,b) for k in ('before','after')})==1
    if len({int(a['source']),int(a['neighbor']),int(b['neighbor'])})<3:return 'same_neighbour'
    L,R=(float(x['half_um']) for x in (a,b))
    if abs(float(a['primary_before_um'])+d-float(b['primary_before_um']))>1.e-4:return 'inconsistent_interval'
    if min(float(a['primary_before_um'])-L,float(b['primary_after_um'])-R)<30.:return 'short_primary'
    for r,extent in [(a,max(L,d+R)),(b,max(R,d+L))]:
        if min(float(r['other_'+k+'_um']) for k in ('before','after'))<math.hypot(extent+30.,35.)*1.025:return 'short_neighbour'
    return 'included_domain'
def groups():
    routes=defaultdict(list)
    for r in read_positions():
        routes[r['board'],int(r['source'])].append({k:v for k,v in r.items() if k in ('board','source','event','neighbor','half_um','folded_deg','primary_station_mm','primary_first','primary_last')
            or k.startswith(('k1_','k2_')) or k.endswith(('_before_um','_after_um'))})
    parts=defaultdict(list);count=Counter();forced=[]
    old={('G4',417,341,342),('G6',118,208,217)}
    for key,rows in routes.items():
        rows.sort(key=lambda r:float(r['primary_station_mm']))
        for a,b in zip(rows,rows[1:]):
            d=1000*(float(b['primary_station_mm'])-float(a['primary_station_mm']))
            if not EDGES[0]<=d<EDGES[-1]:continue
            index=bisect.bisect_right(EDGES,d)-1
            record=(a,b,d)
            use='prior_control' if ident(record) in old else valid(*record)
            count[key[0],index,use]+=1
            if use!='included_domain':continue
            parts[key[0],index].append(record)
            if key[0]=='G5' and key[1] in (238,427) and '1602' in (a['event'],b['event']) and {a['event'],b['event']}&{'1211','1213'}:forced.append(record)
    return parts,count,forced
def plan():
    parts,count,forced=groups()
    sample={};reasons=defaultdict(list);control=set()
    def add(z,reason,fine):
        k=ident(z);sample[k]=z;reasons[k].append(reason)
        if fine:control.add(k)
    assert len(forced)==2
    for z in forced:add(z,'G5_third_crossing',True)
    known={('G4',974,405,404),('G4',623,652,653),('G4',623,653,656),('variable_radius',148,8,10)}
    for (b,i),g in sorted(parts.items()):
        for pair in g:
            if ident(pair) in known:add(pair,'archived_pair_or_triple',True)
        g=sorted(g,key=lambda q:(q[2],ident(q)))
        add(g[len(g)//2],'middle_separation',i in (1,4))
        g=sorted(g,key=lambda q:(min(abs(float(r['folded_deg'])) for r in q[:2]),ident(q)))
        add(g[0],'shallow',i in (0,3,5,7))
        add(g[-1],'steep',False)
        if EDGES[i]<1000.:
            add(g[len(g)//3],'lower_tercile_angle',False)
            add(g[2*len(g)//3],'upper_tercile_angle',False)
    assert known<=control
    tasks=[(z,'M') for k,z in sorted(sample.items())]+[(sample[k],'F') for k in sorted(control)]
    info=[]
    for (b,i,u),v in sorted(count.items()):
        r=dict(board=b,left_um=EDGES[i],right_open_um=EDGES[i+1],domain=u,adjacent_pairs=v)
        if u=='included_domain':
            a={ident(x) for x in parts[b,i]}
            r.update(medium=len(a&sample.keys()),fine=len(a&control))
        info.append(r)
    return tasks,info,reasons
def guard(start,key):
    while True:
        cpu=psutil.cpu_percent(interval=.4);mem=psutil.virtual_memory().available/2**30;free=shutil.disk_usage(S).free/2**30
        with (Q/'resource.csv').open('a',newline='') as f:csv.writer(f).writerow([utc(),cpu,mem,free,key])
        if cpu<(84 if start else 90.) and mem>(1.95 if start else 1.75) and free>24. and not (Q/'pause').exists():return
        time.sleep(20)
def run(skip=False):
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    for p in (Q,HOME,OUT):p.mkdir(exist_ok=True,parents=True)
    if not skip:guard(True,'setup')
    tasks,info,reasons=plan()
    sig=uid([sha(__file__),sha(Path(__file__).with_name('cluster_check.py')),sha(Path(__file__).with_name('junction_sensitivity.py')),tasks])
    jwrite(Q/'plan.json',dict(signature=sig,jobs=[[t,*ident(z),z[2],reasons[ident(z)]] for z,t in tasks]))
    print(utc(),Counter(t for z,t in tasks),sum(z['adjacent_pairs'] for z in info),sum(z['adjacent_pairs'] for z in info if z['domain']=='included_domain'),flush=True)
    cwrite(OUT/'tail_coverage.csv',info)
    if skip:return
    data=[]
    def mark(job=None,failed=None):
        jwrite(Q/'checkpoint.json',dict(utc=utc(),signature=sig,total=len(tasks),completed=len(data),
                                  active=[job] if job else [],failed=failed or []))
    for z,t in tasks:
        key='_'.join(map(str,[t,*ident(z)]));p=HOME/(key+'.json')
        if not p.exists():
            mark(key)
            guard(False,key)
            start=time.monotonic()
            try:r=solve(z,t,0.)
            except Exception:
                mark(None,[key]);jwrite(HOME/(key+'.error.json'),dict(error=traceback.format_exc(),utc=utc()));raise
            r['selection']=reasons[ident(z)]
            jwrite(p,dict(utc=utc(),seconds=time.monotonic()-start,signature=sig,result=r))
        r=jread(p);assert r['signature']==sig
        data.append(r['result']);mark()
        print(utc(),len(data),key,round(z[2],3),round(r['seconds'],1),round(data[-1]['fund_nonadditive_db'],7),flush=True)
    cwrite(OUT/'tail_controls.csv',data)
if __name__=='__main__':run('--run' not in sys.argv)

