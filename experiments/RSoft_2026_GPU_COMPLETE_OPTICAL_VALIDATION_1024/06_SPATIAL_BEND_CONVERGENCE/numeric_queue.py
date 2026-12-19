"""Create exact independent M/F continuations for planar groups and fabrication stresses.
The programme reads prior plans and observations, never the previous launcher.
No physical propagation is performed by this programme.
"""
from prepare_migration import S,P,R,V,sha,queue
from pathlib import Path
from collections import Counter,defaultdict
from functools import lru_cache
import sys,math,json,csv,gzip
sys.dont_write_bytecode=True
sys.path.insert(0,str(V/'scripts'))
from common import jread,uid,cread,cwrite
from dataclasses import asdict
from field import LEVELS
D=V/'12_robustness'
SRC={s:sha(V/'scripts'/s) for s in ['field.py','planar.py','planar_stress.py','process_stress.py']}
SIG={r['tier']:r for r in cread(V/'05_numerical_convergence/prefix_audit.csv')}
PANEL=P/'numeric'
XY={'xy_plus':1.001,'xy_minus':.999}
@lru_cache(maxsize=8)
def cache(label):
    p=S/'common_ref'/(label+'.json')
    assert sha(p)==SIG[label]['file_sha256']
    a=jread(p)
    assert SIG[label]['run_identity']==a['key']==uid(['straight-1',SRC,label,a['cfg'],a['ends']])
    assert max(z['max_diff'] for z in a['tests'])<1.e-9
    return a
def unit(row):
    return dict(**row,key=uid(row))
def item_planar(op,t,body,*,test=False):
    a=cache(op);xy=XY.get(op,1.)
    rec=dict(family='check_planar' if test else ('planar_F' if op=='F' else 'process_planar'),scenario=op,
         cfg=a['cfg'],nominal_id=uid(body),source_straight=SIG[op]['file_sha256'],context='independent scalar FFT/DCT')
    if t=='block':
        assert body[1]=='F' and body[2]=='block'
        k=body[3];seq=body[4]
        assert len(seq)==1 and a['ends'][k]==seq[0][0]*1000
        rec.update(type='one',name=k,seq=seq,ref={k:a['ref'][k]},length_mm=seq[0][0],members=[k])
    elif t=='prefix':
        targets=[(x*xy*1000.,i) for x,i in body['ends']]
        assert all(a['ends'][i]==L for L,i in targets)
        members=[i for L,i in targets]
        rec.update(type=t,name=members[0],k_um=body['k']*.001/xy,ends=targets,ref={i:a['ref'][i] for i in members},
            length_mm=max(k[0] for k in targets)/1000.,members=members)
    else:
        assert t=='group'
        seq=[[L*xy,k/xy] for L,k in body['sequence']]
        assert len(seq)>1
        rec.update(type=t,name=body['id'],seq=seq,members=[body['id']],length_mm=sum(x[0] for x in seq))
    return rec
def immutable_input(d,data):
    d.mkdir(exist_ok=True,parents=True)
    p=d/'input.json'
    b=(json.dumps(data,ensure_ascii=False,allow_nan=False,indent=2)+'\n').encode('utf-8')
    if p.exists():assert p.read_bytes()==b,p
    else:p.write_bytes(b)
def batch(name,items,pri,dep=(),ram=150):
    d=PANEL/name
    data=dict(source=SRC,items=[unit(x) for x in items])
    immutable_input(d,data)
    return dict(id='bnum_'+name,lane='num',cmd=['python','-B','../../numeric_worker.py'],
        cwd=d.relative_to(R).as_posix(),priority=pri,ram=ram,threads=1,timeout=43200,
        deps=list(dep),expects=['complete.json'])
def history():
    planar={(r['tier'],r['group_id']):[float(r[k+'_db']) for k in ('fund','guided')] for r in cread(V/'03_real_geometry_simulations/planar_blocks.csv')}
    with gzip.open(D/'planar_response.csv.gz','rt',encoding='utf-8-sig',newline='') as f:
        shifted={(r['scenario'],r['id']):[float(r[k+'_db']) for k in ('fund','guided')] for r in csv.DictReader(f)}
    shifted.update({(r['scenario'],r['id']):[float(r[k+'_db']) for k in ('fund','guided')] for r in cread(D/'change_in_blocks.csv') if r['base']=='M'})
    pending=defaultdict(set)
    for r in cread(D/'board/process_coverage.csv'):
        for h in json.loads(r['missing_ids']):
            pending[r['scenario'],h].add(r['board'])
    assert len(pending)==1224
    return planar,shifted,pending
def workload():
    planar,shifted,pending=history()
    controls=[];jobs=[]
    raw3=jread(S/'queues/fab_library/plan.json')
    rawB=jread(S/'queues/fab_B/plan.json')
    rawF=jread(S/'queues/planar/plan.json')
    def make_3d(r,op,family):
        k=r['id'];seq=r['sequence']
        return dict(family=family,scenario=op,cfg=r['options'],seq=seq,name=k,nominal_id=uid(r),
             members=[k],context='independent scalar FFT, exact two-arm step breaks',length_mm=sum(v[0] for v in seq)/1000.)
    has=lambda op,h:(op,h) in shifted
    can3=[]
    for q in raw3:
        op=q['tier'][4:-2];k=q['id']
        assert op+'_M'==q['tier'][4:]
        if has(op,k):can3.append(q);continue
        jobs.append(make_3d(q,op,'process_3d'))
    known3=min(can3,key=lambda q:sum(a[0] for a in q['sequence']))
    k=known3['id'];op=known3['tier'][4:-2]
    controls.append(dict(make_3d(known3,op,'check_3d'),compare={k:shifted[op,k]}))
    canB=[]
    for q in rawB:
        op=q['scenario']
        names=[q['id']] if q['kind']=='group' else [z[1] for z in q['ends']]
        have={has(op,n) for n in names}
        assert len(have)==1
        if True in have:
            if op=='xy_plus' and q['kind']=='prefix' and len(names)==1:canB.append(q)
            continue
        jobs.append(item_planar(op,q['kind'],q))
    knownB=min(canB,key=lambda q:q['ends'][0][0])
    op=knownB['scenario'];k=knownB['ends'][0][1]
    controls.append(dict(item_planar(op,'prefix',knownB,test=True),compare={k:shifted[op,k]}))
    canF=[]
    for q in rawF:
        if q[1]!='F' or q[2]!='block':continue
        k=q[3]
        if ('F',k) in planar:
            if len(q[4])==1:canF.append(q)
            continue
        jobs.append(item_planar('F','block',q))
    knownF=min(canF,key=lambda q:q[4][0][0]);k=knownF[3]
    controls.append(dict(item_planar('F','block',knownF,test=True),compare={k:planar['F',k]}))
    members=[(x['scenario'],k) for x in jobs for k in x['members']]
    assert len(members)==len(set(members))==257+439+4418,(len(members),len(set(members)))
    assert set(pending)<=set(members)
    priority_key=dict(contrast_plus=0,pitch_minus=1,pitch_plus=2,lambda_minus=3,lambda_plus=4,xy_minus=5,xy_plus=6)
    def classify(q):
        op=q['scenario'];l=q['length_mm'];fam=q['family']
        if fam=='planar_F':return 24+min(5,l/8)
        access=set.union(*(pending.get((op,k),set()) for k in q['members']))
        if not access:return 45+priority_key[op]
        rank=0 if 'O2' in access else 1 if 'O1' in access or 'O3' in access else 2
        return 17+priority_key[op]*1.25+.3*rank
    for q in jobs:
        q['priority']=classify(q)
        q['boards']=sorted(set.union(*(pending.get((q['scenario'],k),set()) for k in q['members'])))
    return controls,jobs
def submit():
    controls,items=workload()
    qc=[batch(q['family']+'_'+q['scenario'],[q],14+i*.1) for i,q in enumerate(controls)]
    target=P/'40_independent_gate.queue.jsonl'
    queue(target,qc)
    by=defaultdict(list)
    for q in items:by[q['family'],q['scenario'],q['priority']].append(q)
    mapped=[];specs=[];panel=Counter()
    for (family,op,pri),v in sorted(by.items(),key=lambda kv:kv[0][2]):
        groups=[];u=[];total=0
        for q in sorted(v,key=lambda x:(-len(x['boards']),x['length_mm'],x['name'])):
            w=q['length_mm']*(2.8 if family=='process_3d' else 2.4 if family=='planar_F' else (2 if q['type']=='group' else 1))
            if u and (total+w>95 or len(u)>=12):
                groups.append(u);u=[];total=0
            u.append(q);total+=w
        if u:groups.append(u)
        for i,chunk in enumerate(groups):
            tag=('proc3d' if family=='process_3d' else 'procB' if family=='process_planar' else 'bend')+'_'+op
            panel[tag]+=1;name=tag+'_'+str(panel[tag]).zfill(4)
            dep=qc[{'process_3d':0,'process_planar':1,'planar_F':2}[family]]['id']
            spec=batch(name,chunk,pri+i*.0001,[dep],ram=155)
            specs.append(spec)
            for q in chunk:
                k=unit(q)['key']
                for member in q['members']:
                    mapped.append(dict(id=spec['id'],name=member,scenario=op,family=family,priority=spec['priority'],boards=q['boards'],
                       key=k,raw_path=spec['cwd']+'/out_'+k[:20]+'.json',nominal_id=q['nominal_id']))
    cwrite(P/'numeric_schedule.csv',mapped)
    print(len(mapped),'local outputs',len(specs),'batches',panel,flush=True)
    queue(P/'41_independent.queue.jsonl',specs)
if __name__=='__main__':submit()
