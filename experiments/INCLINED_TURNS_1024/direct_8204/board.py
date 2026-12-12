"""One geometric input: a complete 1024-route native board. No solution catalogue is loaded."""
import argparse,csv,math,json,random,sys
from pathlib import Path
from collections import defaultdict
ROOT=Path(__file__).resolve().parent
EXP=ROOT.parent
BASE=EXP/'zero_crossing_1024/result/routes_l3d.json'
sys.path[:0]=[str(EXP/'optimize_1024/master'),str(EXP/'optimize_1024/proof')]
from solve import g,expand,profile,read,sha,write,require
from corner import best,ids
from paths import existing,index,split
from tangents import tangent,INWARD

def native(src):
    d=read(src)
    routes=[dict(**{key:r[key] for key in g.IDENTITY},parts=r['parts']) for r in d['routes']]
    routes.sort(key=lambda r:r['route_id'])
    require([r['route_id'] for r in routes]==list(range(1,1025)),'coverage')
    return routes

def ports(r):
    return r['parts'][0]['primitives'][0]['p0'],r['parts'][-1]['primitives'][-1]['p1']

def returns(routes):
    # Find a largest noninterleaving family on each side and interface.
    edges=defaultdict(dict);out={}
    for r in routes:
        if r['relation']!='same':continue
        side=r['source_side']
        axis=int(side in 'EW')
        edges[(side,r['start_z_mm'])][r['route_id']]=sorted(round(1000*p[axis]) for p in ports(r))
    for group in edges.values():
        selected=ids(best(group)[4][0])
        for rank,j in enumerate(sorted(selected,key=lambda i:(group[i][1]-group[i][0],i))):
            r=routes[j-1]
            out[j]=tangent(r,.01,.01,radius=15.005+.085*rank)
    return out

def shape(r,key,locked):
    # Option 0 is a short common tangent. The original projection remains available.
    rid=r['route_id']
    if key==-2:return locked[rid]
    if key==17:return existing(r)
    require(key>=0,'key')
    p,q=ports(r); dx,dy=INWARD[r['source_side']]
    f=(q[0]-p[0])*dx+(q[1]-p[1])*dy
    u=abs((q[1]-p[1])*dx-(q[0]-p[0])*dy)
    if r['relation']=='opposite' and u<1.e-8:
        return existing(r) if key==0 else []
    rng=random.Random(972571*rid+391*k0(key))
    left,right=[rng.uniform(5.35,9.5) for _ in range(2)]
    if 1<=key<=16:
        a,b=[(.125,.125),(-.125,-.125),(-.25,-.25),(-.5,-.5),(-1,-1),(-2,-2),(-.25,0),(0,-.25),
             (.25,-.25),(-.25,.25),(-.75,0),(0,-.75),(-3,-3),(-4,-4),(.5,.5),(1.,1.)][key-1]
        left+=a;right+=b
    if key>=18:
        if key%3==0:left,right=[rng.uniform(.6,18.) for _ in range(2)]
        if key%3==1:left,right=[rng.uniform(2.8,6.5) for _ in range(2)]
    if r['relation']=='adjacent':
        if min(f,u)<15.25:return existing(r) if key==0 else []
        left=min(left,f-15.14);right=min(right,u-15.14)
    if r['relation']=='same':right=left
    return tangent(r,left,right)

def k0(k):
    return k if k>=18 else 0

def put(f,ps):
    fields=[len(ps)]
    for p in ps:fields.extend([*p['p0'],0,*p['p1'],0,*p.get('center',(0,0)),0,abs(p.get('sweep',0))])
    print(*fields,file=f)

def audit(routes,ref):
    parts=[];rows=[]
    for r,base in zip(routes,ref):
        spans=list(expand(r))
        rows.append(profile(r,spans,base));parts.extend(spans)
    require(len(rows)==len(routes)==1024,'size')
    levels={s.lo/2000 for s in parts if s.lo==s.hi}
    require(levels==g.LEVELS,'platforms')
    c=g.clearance(parts);require(c['pass_'],c['examples'])
    v=dict(experimental_geometry_pass=True,routes=1024,port_poses=2048,
        clearance=c,distinct_levels=len(levels),same_plane_crossings=0,
        optical_loss_evaluated=False,g3_compatible=False,
        min_3d_radius_mm=min(s.arc.radius for s in parts if s.arc.center),
        no_lift=sum(q['lifts']==0 for q in rows),at_most_two=sum(q['lifts']<=2 for q in rows),
        max_route_lifts=max(q['lifts'] for q in rows),
        **{k:sum(q[k] for q in rows) for k in ('lifts','turnbacks','total_abs_dz_mm','length_mm','total_turning_rad')},
        **{k:max(q[k] for q in rows) for k in ('max_position_error_mm','max_unit_tangent_error')})
    return rows,v

def extrema_bound(routes):
    """A restricted bound only: preserve, in order, EVERY extremal height."""
    runs=[]
    for r in routes:
        merged=[]
        for part in r['parts']:
            if part['kind']=='flat':continue
            delta=round(1000*(part['z1']-part['z0']))
            if merged and merged[-1]*delta>0:merged[-1]+=delta
            else:merged.append(delta)
        runs.extend(merged)
    return dict(monotone_runs=len(runs),min_lifts_preserving_extrema=sum((abs(x)+449)//450 for x in runs))

def initial(src,routes,bank):
    rows,v=audit(routes,routes)
    require(v['lifts']==8204,'expected the 8204-lift board')
    v.update(board_sha256=sha(src),bank_size=bank,**extrema_bound(routes))
    v.pop('g3_compatible')
    locked=returns(routes)
    v.update(same_edge_ids=sorted(locked))
    return rows,v,locked

def prepare(src,wd,bank):
    routes=native(src)
    wd.mkdir(parents=True,exist_ok=True)
    rows,v,locked=initial(src,routes,bank)
    with (wd/'locks.in').open('w') as f:
        print(len(locked),file=f)
        for i,ps in sorted(locked.items()):print(i,file=f);put(f,ps)
    write(wd/'baseline.json',v)
    print('input',v['lifts'],len(locked),flush=True)
    with (wd/'board.in').open('w') as f:
        print(len(routes),bank+1,file=f)
        for r,row in zip(routes,rows):
            spans=list(expand(r))
            print(r['route_id'],index(r['start_z_mm']),row['lifts'],round(row['total_abs_dz_mm']*20),row['length_mm'],len(spans),file=f)
            for x in spans:
                p=x.arc
                print(*p.p,*p.q,*(p.center or [0,0,0]),p.angle,file=f)
            for k in range(bank+1):put(f,shape(r,k,locked))
    print('ready',wd,flush=True)

def render(src,folder,check=False):
    routes=native(src)
    ref=native(src)
    locked=returns(routes)
    seen=set()
    for line in (folder/'moves.txt').read_text().splitlines():
        rid,key,*fields=line.split()
        rid=int(rid);r=routes[rid-1]
        require(r['route_id']==rid and rid not in seen and len(fields)%3==0,'schedule')
        seen.add(rid)
        js=[(int(i),float(u),int(z)) for i,u,z in zip(fields[::3],fields[1::3],fields[2::3])]
        r['parts']=split(shape(r,int(key),locked),index(r['start_z_mm']),js)
        for p in r['parts']:
            if p['kind']=='transition':
                dx,dy=(v-u for u,v in zip(p['start'],p['end']))
                p['direction']=[dx/math.hypot(dx,dy),dy/math.hypot(dx,dy)]
    require(len(seen)==1024,'missing routing decisions')
    out=folder/'routes_spatial.json'
    board=dict(schema='inclined_biarc_board_v1',units='mm',routes=routes)
    if not check:out.write_text(json.dumps(board,separators=(',',':'),allow_nan=False),encoding='utf8')
    require(read(out)==board,'replay')
    rows,v=audit(read(out)['routes'],ref)
    v.update(board_sha256=sha(out),source_sha256=sha(src),schedule_sha256=sha(folder/'moves.txt'))
    if check:require(v==read(folder/'validation.json'),'report')
    else:
        write(folder/'validation.json',v)
        with (folder/'routes.csv').open('w',encoding='utf-8-sig',newline='') as f:
            w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    print(folder,v['lifts'],v['length_mm'],v['no_lift'],v['at_most_two'],v['max_route_lifts'])

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('folder',type=Path)
    p.add_argument('--src',type=Path,default=BASE)
    p.add_argument('--bank',type=int)
    p.add_argument('--verify',action='store_true')
    a=p.parse_args()
    if a.bank:prepare(a.src,a.folder,a.bank)
    else:render(a.src,a.folder,a.verify)
