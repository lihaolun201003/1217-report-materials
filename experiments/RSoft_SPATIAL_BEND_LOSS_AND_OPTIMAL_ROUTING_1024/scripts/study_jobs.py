"""Supplemental BeamPROP panels. Main sequences are immutable across panels."""
from native_queue import *
from spatial import BOARDS,routes,derive
from sweep import devices
from collections import Counter
from functools import lru_cache
import math

C0=CONFIGS['M']
CONFIGS.update({'X':dict(dx=.175,dz=.375,pad=24.5),
       'Z':dict(dx=.125,dz=.25,pad=24),'R':dict(dx=.2,dz=.5,pad=24),
       'dz025':dict(dx=.25,dz=.25,pad=24),
       'repeat':C0,'route':C0,'isolated':C0,'routeF':CONFIGS['F'],
       'TE':dict(C0,vector=1,pol=0),'TM':dict(C0,vector=1,pol=1),
       'alias':C0,'adi':dict(C0,order=1),'law149':dict(C0,profile_n=1.5),
       'law151':dict(C0,profile_n=1.5065),'tight':dict(C0,pad=20),
       'lead50':dict(C0,lead=50),'pilot':C0,'semiX':dict(C0,vector=1,pol=0),
       'semiY':dict(C0,vector=1,pol=1),'sweep':C0,'sweepF':CONFIGS['F'],
       'adaptive':C0,'cascade':C0,'cascadeF':CONFIGS['F']})
@lru_cache(maxsize=1)
def selection():
    db=jread(G/'centerlines.json');occ=cread(G/'occurrences.csv')
    pairs=cread(G/'matched_endpoints.csv')
    h=next(x['id'] for x in occ if x['route_id']=='741' and x['board']=='Z1778')
    q=[v for rid in [637,897,139,643,793,873,629,650,973,697,701] for x in pairs if int(x['route_id'])==rid for v in [x['new_id'],x['control_id']]]
    core=list(dict.fromkeys([q[0],h,q[1]]+q[:4]+[r['id'] for r in occ if r['board']=='Z1778']+q+
        [r['id'] for r in occ if r['board']=='Z2177']))
    assert len(core)==49
    return db,core
def matched_panel(group,tier,kind='sample',refname='A'):
    assert len(group)>0
    length=max(sum(v[0] for v in seq) for seq in group.values())
    straight=job(refname,[[math.ceil(length+1),0,0]],tier,ref=True,kind='reference')
    return [straight]+[job(h,seq,tier,kind=kind) for h,seq in group.items()]

def planar_panel():
    rows=cread(G/'planar_domains.csv')
    choose=set()
    for scheme,n in [('Z1778',6),('LIB',8),('variable_radius',3),('G4',3),('Z8204',3)]:
        # Select by geometry and frequency, never by the agreement of the answers.
        pool=[r for r in rows if r[scheme]]
        for k in [1,2]:
            part=[r for r in pool if min(int(r['n_arcs']),2)==k]
            if not part:continue
            part.sort(key=lambda r:float(r['total_length_mm']))
            for u in np.linspace(0,len(part)-1,n if k==1 else min(n,3),dtype=int):
                choose.add(part[u]['group_id'])
            choose.add(max(part,key=lambda r:int(r[scheme]))['group_id'])
    for r in rows:
        if r['n_arcs']=='1' and abs(float(r['r_min'])-15)<1.e-6:continue
        if any(int(r[b] or 0)>2 for b in ['G4','variable_radius','G5','G6','G7','Z1778','Z8204','Z2993','Z2177','Z2188','Z2015']):
            choose.add(r['group_id'])
    return {r['group_id']:[[L*1000,k*.001,0] for L,k in json.loads(r['sequence'])] for r in rows if r['group_id'] in choose}

def full_routes():
    out={}
    for tag,ids in [('Z2177',[637,897]),('Z2188',[637,897]),('Z1778',[741,117,637,897,1,1024])]:
        group=routes(BOARDS[tag])
        for rid in ids:
            r=group[rid-1]; d=derive(r['parts'])
            assert d['stats']['n_arcs']<=16
            out[f'L{tag}_{rid}']=d['sequence']
    return out

def sequence_batch(key):
    db,core=selection()
    picks=lambda ix:{h:db[h]['sequence'] for h in ix}
    full=picks(core)
    v0={f'V{h}':vertical(h) for h in [50,100,150,200,250,300,350,400,450,700]}
    b0={f'P{a}':[[15000*math.radians(a),1./15000,0]] for a in [2,5,15,45,90]}
    if key=='medium':return plans()['all']
    if key=='anchors':
        return [job(k,seq,'M',kind='anchor') for k,seq in {**v0,**b0}.items()]
    if key=='simcheck':
        return [j for t in ['TE','TM','adi'] for j in matched_panel(dict(V50=vertical(50)),t,kind='polarization_check')]
    if key in ('fine','fine_core','fine_remaining'):
        fine=plans()['fine']+[job(k,seq,'F',kind='anchor') for k,seq in {**v0,**b0}.items()]
        if key=='fine':return fine
        return [j for j in fine if ((j['name'] in core or j['ref'] or j['kind']=='anchor')==(key=='fine_core'))]
    if key=='coarse':
        return matched_panel({**full,**v0,**b0},'C')
    if key=='ultra':
        return matched_panel({**full,**v0,**b0},'U')
    if key=='controls':
        return [j for t in ['wide','tbc','shift','ports','dz025','R','adi'] for j in matched_panel({**picks(core[:5]),'V50':vertical(50),'V450':vertical(450)},t)]
    if key=='reference_check':
        # Exact individual straight, repeated device and original common-ruler result.
        out=[]
        for h,seq in {**picks(core[:3]),'V50':vertical(50),'V450':vertical(450)}.items():
            t='repeat'
            out.append(job('A_'+h,seq,t,ref=True,kind='reference'))
            out.append(job(h,seq,t,kind='repeat'))
        return out
    if key=='polarization':
        cases={**picks(core[:5]),'P45':b0['P45'],'V450':v0['V450']}
        return [j for t in ['semiX','semiY'] for j in matched_panel(cases,t,'polarization')]
    if key=='symmetries':
        out=[]
        for h,seq in {**picks(core[:2]),'V450':v0['V450'],'P45':b0['P45']}.items():
            for transform,A in [('mx',[[-1,0],[0,1]]),('my',[[1,0],[0,-1]]),('rot90',[[0,-1],[1,0]])]:
                trans=[[l,*np.matmul(A,[x,y]).tolist()] for l,x,y in seq]
                if trans==seq:continue
                out.append(job(transform+'_'+h,trans,'M',kind='symmetry'))
        return out
    if key in ['sweep','adaptive']:
        path=ROOT/'04_parameter_sweep'/('initial.json' if key=='sweep' else 'adaptive.json')
        return matched_panel({i:r['sequence'] for i,r in jread(path).items()},key,'controlled_'+key)
    if key=='sweepF':
        # Entire E/F pairs, including the extremes and independent signed controls.
        d=devices()
        return matched_panel({i:r['sequence'] for i,r in d.items() if (r['height'] in [-450,50,250,450] and r['theta'] in [5,30,90] and r['R']==15
                             and (r['run_mm'] in [2.,None] and r['peak_to_through_angle_ratio'] in [4.,None])) or r['R'] in [30,50]},'sweepF','sweep_check')
    if key=='prefix':
        return [job('prefix15',[[47124.,1./15000,0]],t,kind='prefix_check') for t in ['M','F','U']]
    if key=='planar':
        return matched_panel(planar_panel(),'isolated','planar_check')
    if key=='route':return matched_panel(full_routes(),'route','full_route')
    if key=='routeF':
        cases={k:v for k,v in full_routes().items() if k in ['LZ2177_637','LZ2188_637','LZ1778_741','LZ2177_897','LZ2188_897']}
        return matched_panel(cases,'routeF','full_route')
    if key=='extra':
        return matched_panel({**picks(core[:5]),'V50':v0['V50'],'P45':b0['P45']},'X')
    if key=='sensitivity':
        return [j for t in ['law149','law151','lead50','tight'] for j in matched_panel(picks(core[:2]),t)]
    raise KeyError(key)

def panel(keys):
    p=[]
    for key in keys:p+=sequence_batch(key)
    ids=[(a['tier'],a['name']) for a in p]
    assert len(set(ids))==len(ids),[x for x,n in Counter(ids).items() if n>1]
    return p
def summary(keys):
    for key in keys:
        plan=panel([key])
        ns=sum(a['settings']['length_um']/a['settings']['dz']*(a['settings']['pad']/24*.25/a['settings']['dx'])**2 for a in plan)
        print(key,len(plan),round(ns/1.e6,3),round(ns/91/7/3600,3))
def run_locked(keylist,label,workers,wait=False):
    with (S/'native.lock').open('a+b') as fp:
        if not fp.tell():fp.write(b'X');fp.flush()
        while True:
            fp.seek(0)
            try:msvcrt.locking(fp.fileno(),msvcrt.LK_NBLCK,1);break
            except OSError:
                if not wait:raise
                time.sleep(20)
        run(panel(keylist),label,workers)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('keys',nargs='+')
    p.add_argument('--label',default='native_study')
    p.add_argument('--workers',type=int,default=8)
    p.add_argument('--summary',action='store_true')
    p.add_argument('--wait',action='store_true')
    a=p.parse_args()
    if a.summary:summary(a.keys)
    else:run_locked(a.keys,a.label,a.workers,a.wait)

