"""Catalog and deterministic recovery of level/shape solutions."""
import argparse,csv,json,math,random,sys
from pathlib import Path
HOME=Path(__file__).resolve().parent
T=HOME/'support/ten_ideas_1024'
E=HOME/'support/elegant_3d_1024'
sys.path[:0]=[str(T/'pool'),str(E),str(E/'spatial')]
from pool import a,metrics,read,sha,write,require
from paths import existing,split,index,length
from curves import tangent,ROUTES,INWARD
from skew import endpoints,unit,sub
BASE=T/'corridor/narrow'

def catalog(r,k):
    rid=r['route_id']
    if k==-2:
        return next(t['parts'][0]['primitives'] for t in read(HOME/'proof/direct.json')['routes'] if t['route_id']==rid)
    require(k>=0,'negative key')
    if k==0:
        return [] if any(t['kind']=='skew_turn' for t in r['parts']) else existing(r)
    route=ROUTES[rid]
    p=route['parts'][0]['primitives'][0]['p0']
    q=route['parts'][-1]['primitives'][-1]['p1']
    dx,dy=INWARD[r['source_side']]
    f=(q[0]-p[0])*dx+(q[1]-p[1])*dy
    u=abs((q[1]-p[1])*dx-(q[0]-p[0])*dy)
    same=route['relation']=='same'
    if k>=225:
        from proof.direct import PathBuilder
        rng=random.Random(410141*rid+39391*k)
        h=rng.uniform(3.3,8.7)
        t=rng.uniform(3.3,8.7)
        path=PathBuilder(p,(dx,dy))
        if r['relation']=='opposite' and u<1e-8:
            b=rng.uniform(-min(9,p[0]*abs(dy)+p[1]*abs(dx)-.2),min(9,149.8-p[0]*abs(dy)-p[1]*abs(dx)))
            R=rng.uniform(15.01,40)
            if abs(b)<.02:return []
            turn=math.copysign(math.acos(1-abs(b)/(2*R)),b*(dx-dy))
            w=f-h-t-4*R*math.sin(abs(turn))
            if w<1:return []
            path.line(h);path.turn(R,turn);path.turn(R,-turn)
            path.line(w);path.turn(R,-turn);path.turn(R,turn);path.line(t)
            return path.ps
        high=min(34.,u*.5-.1) if same else (min(42.,f-h-.2,u-t-.2) if r['relation']=='adjacent' else 39.)
        if high<15.01:return []
        import curves
        saved=curves.R
        try:
            curves.R=15.+.001+(high-15.001)*rng.random()**2
            body=tangent(route,h,h if same else t)
            for part in body:
                if part['kind']=='arc':part['radius']=curves.R
            return body
        finally:curves.R=saved
    if r['relation']=='opposite' and u<1e-8:return []
    rng=random.Random(rid*573713+k*47237)
    anchor=catalog(r,0)
    if len(anchor)==5:
        left,right=length(anchor[0]),length(anchor[-1])
    else:left=right=7.
    fixed=[(.125,.125),(-.125,-.125),(-.25,-.25),(-.5,-.5),(-1,-1),(-2,-2),(-.25,0),(0,-.25),
           (.25,-.25),(-.25,.25),(-.75,0),(0,-.75),(-3,-3),(-5,-5),(.5,.5),(1.,1.)]
    if k<=len(fixed):
        dl,dr=fixed[k-1]
        if same and dl==0:dl=dr
        left+=dl;right+=dr
    elif k%5==0:
        left,right=[rng.uniform(.5,18) for _ in range(2)]
    elif k%5==1:
        left,right=[rng.uniform(3.4,8) for _ in range(2)]
    elif k%5==2:
        scale=10**rng.uniform(-1.2,.6)
        left+=rng.uniform(-scale,scale);right+=rng.uniform(-scale,scale)
    elif k%5==3:
        left+=rng.uniform(-3.,.8);right+=rng.uniform(-3.,.8)
    else:
        if k%2==0 or same:left=rng.uniform(.25,13)
        else:right=rng.uniform(.25,13)
    if same:right=left
    if min(left,right)<.08:return []
    if route['relation']=='adjacent':
        if f<15.25 or u<15.25:return []
        left=min(left,f-15.13);right=min(right,u-15.13)
    return tangent(route,left,right)

def send(f,ps):
    fields=[len(ps)]
    for p in ps:fields.extend([*p['p0'],0,*p['p1'],0,*p.get('center',(0,0)),0,abs(p.get('sweep',0))])
    print(*fields,file=f)

def archive(folder):
    file=folder/'routes_spatial.json'
    return file if file.is_file() else folder/'routes_ramp.json'

def source(folder):
    file=archive(folder)
    v=read(folder/'validation.json')
    require(v['experimental_geometry_pass'] and v['board_sha256']==sha(file),'input not verified')
    raw=read(file)
    require(all(t['kind'] in ('flat','transition','skew_turn') for r in raw['routes'] for t in r['parts']),'unsupported parts')
    return raw

def prepare(d,filename,bank):
    routes=source(d)['routes']
    with filename.open('w') as f:
        print(len(routes),bank+1,file=f)
        for r in routes:
            spans=list(a.expand(r))
            n,dist,dz=metrics(r)
            print(r['route_id'],index(r['start_z_mm']),n,dz//50,dist,len(spans),file=f)
            for x in spans:
                p=x.arc
                print(*p.p,*p.q,*(p.center or [0,0,0]),p.angle,file=f)
            for k in range(bank+1):send(f,catalog(r,k))

def audit(routes,old):
    ref=read(a.BASEFILE)['routes']
    refs={r['route_id']:r for r in ref}
    require(len(routes)==len(old)==1024,'1024')
    prev={r['route_id']:r for r in old}
    allparts=[];rows=[];pos=ang=0.;levels=set()
    for rid,r in enumerate(routes,1):
        fixed=refs[rid]
        require(all(r[k]==fixed[k]==prev[rid][k] for k in a.IDENTITY),'changed port')
        spans=list(a.expand(r))
        start=last=endpoints(fixed['parts'][0])[0]
        heading=unit(sub((*fixed['parts'][0]['primitives'][0]['p1'],start[2]),last))
        moving=sign=travel=turn=n=oblique=dz=dist=reversals=0
        for s in spans:
            x=s.arc
            for v in (x.p,x.q):
                require(-1e-7<=v[0]<=150.0000001 and -1e-7<=v[1]<=150.0000001 and -.3500001<=v[2]<=.6500001,'board')
            t0,t1,ds=a.validate_piece(s)
            pos=max(pos,math.dist(last,x.p))
            ang=max(ang,math.dist(heading,t0))
            dist+=ds;turn+=x.angle
            if s.lo==s.hi:
                require(s.lo/2000 in a.LEVELS,'level')
                levels.add(s.lo/2000)
                moving=False
            else:
                delta=x.q[2]-x.p[2]
                if not moving:
                    n+=1;moving=True;dz=0.
                    reversals+=int(sign*delta<0)
                    sign=1 if delta>0 else -1
                    oblique+=int(s.tag[-1]=='inclined_arc')
                dz+=abs(delta);travel+=abs(delta)
                require(delta*sign>0 and dz<=.4500001,'non-monotone or too tall')
            last,heading=x.q,t1
        target=endpoints(fixed['parts'][-1])[1]
        normal=unit(sub(target,(*fixed['parts'][-1]['primitives'][-1]['p0'],target[2])))
        pos=max(pos,math.dist(last,target));ang=max(ang,math.dist(heading,normal))
        require(max(pos,ang)<1.e-7,f'tangent or position {rid} {pos} {ang}')
        before,old_length,old_travel=metrics(prev[rid])
        rows.append(dict(route_id=rid,lifts=n,reversals=reversals,skew_lifts=oblique,length_mm=dist,
          total_abs_dz_mm=travel,total_turning_rad=turn,old_lifts=before,old_length_mm=old_length,old_total_abs_dz_mm=old_travel/1000))
        allparts.extend(spans)
    require(levels==a.LEVELS,'height set')
    clearance=a.clearance(allparts)
    require(clearance['pass_'],clearance['examples'])
    sums={k:sum(r[k] for r in rows) for k in rows[0] if k!='route_id'}
    return rows,dict(experimental_geometry_pass=True,port_poses=2048,routes=len(routes),distinct_levels=len(levels),
        min_3d_radius_mm=min(x.arc.radius for x in allparts if x.arc.center),
        max_position_error_mm=pos,max_unit_tangent_error=ang,clearance=clearance,same_plane_crossings=0,
        max_route_lifts=max(x['lifts'] for x in rows),no_lift=sum(x['lifts']==0 for x in rows),
        at_most_two=sum(x['lifts']<=2 for x in rows),more_lifts=sum(x['lifts']>x['old_lifts'] for x in rows),
        longer=sum(x['length_mm']>x['old_length_mm']+1e-7 for x in rows),
        optical_loss_evaluated=False,g3_compatible=False,**sums)

def render(folder,out,verify=False):
    data=source(folder)
    old=read(archive(folder))['routes']
    done=set()
    for line in (out/'moves.txt').read_text().splitlines():
        ix,k,*fields=line.split()
        rid=int(ix);r=data['routes'][rid-1]
        require(rid==r['route_id'] and rid not in done and len(fields)%3==0,'id')
        done.add(rid)
        jumps=[(int(i),float(u),int(z)) for i,u,z in zip(fields[::3],fields[1::3],fields[2::3])]
        r['parts']=split(catalog(old[rid-1],int(k)),index(r['start_z_mm']),jumps)
        for p in r['parts']:
            if p['kind']=='transition':
                dx,dy=(v-u for u,v in zip(p['start'],p['end']))
                p['direction']=[dx/math.hypot(dx,dy),dy/math.hypot(dx,dy)]
    raw=json.dumps(data,ensure_ascii=False,separators=(',',':'),allow_nan=False)
    rows,v=audit(json.loads(raw)['routes'],old)
    fn=out/'routes_spatial.json'
    if not verify:fn.write_text(raw,encoding='utf8')
    require(raw==fn.read_text(encoding='utf8'),'geometry mismatch')
    v.update(board_sha256=sha(fn),source_sha256=sha(archive(folder)),moves_sha256=sha(out/'moves.txt'),
        geometry_kernel_sha256=sha(E/'spatial/audit.py'))
    if any(int(line.split()[1])==-2 for line in (out/'moves.txt').read_text().splitlines()):
        v.update(direct_sha256=sha(HOME/'proof/direct.json'))
    if verify:require(read(out/'validation.json')==v,'report')
    else:
        write(out/'validation.json',v)
        with (out/'routes.csv').open('w',encoding='utf-8-sig',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=rows[0].keys());writer.writeheader();writer.writerows(rows)
    print(out,v['old_lifts'],v['lifts'],v['length_mm'],v['total_abs_dz_mm'],v['no_lift'],v['reversals'])
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('output',type=Path)
    ap.add_argument('--source',type=Path,default=BASE)
    ap.add_argument('--bank',type=int)
    ap.add_argument('--verify',action='store_true')
    opt=ap.parse_args()
    if opt.bank is not None:prepare(opt.source,opt.output,opt.bank)
    else:render(opt.source,opt.output,opt.verify)
