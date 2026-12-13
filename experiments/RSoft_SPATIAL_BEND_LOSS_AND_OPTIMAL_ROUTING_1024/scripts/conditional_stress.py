"""Change the actual incident and receiving fields, not just the coupling kernel.

Conditional sensitivity only for detected co-directional horizontal intervals.
The independent receiver propagation omits all radiation of the other branches.
No acceptance of full-pair validity. The two grid controls differ deliberately.
"""
from common import *
from xt_stress import TARGET,SKETCH,WORK,db
from xt_incident import conditional,match,assemble,load_routes
from wave_stress import options
from sem_forward import Solver,CONFIGS
from sem_check import guard
from ledger import compressed
from collections import defaultdict
import psutil,argparse,gzip,gc
METHODS=[('h24w',28),('h28w',28),('h28w',40)]
MATERIAL=['nominal',*SKETCH]

def items(tags):
    base='baseline' if set(tags)=={'Z1778','Z2177'} else 'selected'
    root=TARGET/base
    t=jread(root/'inputs.json')
    assert set(t['sections'])==set(tags)
    table={}
    with gzip.open(root/'kernels.csv.gz','rt') as f:
        for r in csv.DictReader(f):
            if r['case'] not in MATERIAL or int(r['cells']) not in [28,40]:continue
            k=r['board'],int(r['section']),r['case'],int(r['cells'])
            assert k not in table
            table[k]=r
    trials=[]
    for tag in tags:
        path=WORK/(tag+'_sections.csv')
        assert sha(path)==t['sections'][tag]
        r=cread(path);p=load_routes(tag);g={}
        for j,q in enumerate(r):
            i,k=int(q['i']),int(q['j'])
            for v in [i,k]:
                if v not in g:g[v]=assemble(p[v-1])
            a,b=g[i],g[k]; m=match(a,b,q)
            trials.append((tag,j,q,a,b,m))
    assert len(trials)*len(MATERIAL)*2==len(table)
    return root,table,trials

def resource(q,job,num,total,first=False):
    while True:
        cpu=psutil.cpu_percent(.35);mem=psutil.virtual_memory().available/2**30
        disk=shutil.disk_usage(S).free/2**30
        with (q/'resource.csv').open('a',newline='') as f:csv.writer(f).writerow([utc(),cpu,mem,disk,num,total,job])
        if (q/'stop').exists():raise InterruptedError
        if cpu<(86 if first else 91) and mem>(1.88 if first else 1.33) and disk>18 and not (q/'pause').exists():break
        time.sleep(12)
    guard()
def change(r,s):
    assert (r['i'],r['j'])==(s['i'],s['j']) and abs(float(r['length_mm'])*1000-float(s['length_um']))<1.e-8
    for k in ['dx_um','dy_um']:assert abs(float(s[k])-float(r[k]))<1.e-9
    q=dict(r)
    for m in ['k0_um_inv','kxx_um_inv','kxy_um_inv','kyy_um_inv','kmax_odd_um_inv']:
        q[m]=float(s[m])
    q.update(p0=math.sin(q['k0_um_inv']*float(s['length_um']))**2,
             pOdd=math.sin(q['kmax_odd_um_inv']*float(s['length_um']))**2)
    return q

def generate(tags):
    root,table,trials=items(tags)
    q=S/'queues'/('material_xt_'+root.name)
    q.mkdir(exist_ok=True,parents=True)
    out=S/'modal_xt'/root.name
    out.mkdir(exist_ok=True,parents=True)
    proof={k:sha(Path(__file__).with_name(k+'.py')) for k in ['xt_incident','sem','sem_forward','conditional_stress']}
    proof.update(kernel=sha(root/'kernels.csv.gz'))
    protocol=uid([proof,tags,METHODS,MATERIAL])
    jwrite(q/'plan.json',dict(tags=tags,methods=METHODS,material=MATERIAL,identity=protocol,references=proof))
    total=len(METHODS)*len(MATERIAL)*len(trials)*2
    done=0;data=[];acc=defaultdict(list)
    for c in MATERIAL:
        for level in ['h24w','h28w']:
            sizes=[i for l,i in METHODS if l==level]
            job=c+'_'+level
            marker=out/(job+'_'+protocol[:16]+'.json')
            if not marker.exists():
                resource(q,job,done,total,True)
                config=CONFIGS[level] if c=='nominal' else options(level,c)[0]
                z=Solver(config,cache=True,save_min=1)
                start=time.monotonic()
                block=[]
                for ix,(tag,j,r,a,b,m) in enumerate(trials):
                    if ix%20==0:resource(q,job,done+len(block),total)
                    for grid in sizes:
                        row=change(r,table[tag,j,c,grid])
                        for axis,x,y in [('i',a,b),('j',b,a)]:
                            v,power=conditional(row,m,x,y,axis,z)
                            entry=dict(board=tag,section=j,case=c,level=level,cells=grid,**v)
                            block.append(entry)
                assert len(block)==len(sizes)*len(trials)*2
                jwrite(marker,dict(id=protocol,rows=block,guide=z.info,elapsed_s=time.monotonic()-start),None)
                del z;gc.collect()
            capture=jread(marker);assert capture['id']==protocol
            print(utc(),job,len(capture['rows']),round(capture['elapsed_s'],2),flush=True)
            for r in capture['rows']:
                acc[r['board'],c,level,r['cells']].append(r);data.append(r)
            done+=len(capture['rows'])
            jwrite(q/'checkpoint.json',dict(utc=utc(),completed=done,total=total,active=[job] if done<total else [],failed=[]))
    assert len(data)==total
    cols=['board','section','case','level','cells','source','victim','entry_mm','shared_mm','aligned','pre_odd_share','local_3_db',
          'outgoing_db_before_alpha','receiver_factor','path_length_mm','path_power','path_db','fund_power','guided_block_end_residual']
    compressed(root/'incident.csv.gz',cols,([r.get(k) for k in cols] for r in data))
    report=[]
    for (tag,c,l,n),events in acc.items():
        pair=defaultdict(float);unknown=set();vsum=defaultdict(float)
        for m in events:
            k=m['source'],m['victim']
            if m['aligned']:pair[k]+=math.sqrt(m['path_power'])
            else:unknown.add(k)
        for k in unknown:pair.pop(k,None)
        for (i,j),a in pair.items():vsum[j]+=a*a
        key=max(pair,key=pair.get);victim=max(vsum,key=vsum.get)
        r=dict(board=tag,case=c,level=l,cells=n,sections=len(events)//2,count=len(pair),deferred=len(unknown),
            source=key[0],victim=key[1],strongest_db=db(pair[key]**2),worst_inbound=victim,conditional_sum_db=db(vsum[victim]),
            max_odd=max(v['pre_odd_share'] for v in events),max_residual=max(v['guided_block_end_residual'] for v in events),
            valid_whole_board=False)
        if l=='h28w' and n==28 and c=='nominal':
            chk=jread(WORK/'incident'/(tag+'_h28w_summary.json'))
            assert abs(r['conditional_sum_db']-chk['max_partial_inbound_db'])<1e-5
        report.append(r)
    for r in report:
        b,=[v for v in report if v['board']==r['board'] and v['level']==r['level'] and v['cells']==r['cells'] and v['case']=='nominal']
        r['shift_vs_nominal_db']=r['conditional_sum_db']-b['conditional_sum_db']
    cwrite(root/'incident_summary.csv',report)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tags',nargs='*',default=['Z1778','Z2177'])
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    generate(p.parse_args().tags)

