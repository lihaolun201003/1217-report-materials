"""Construct replacements for whole parts of a frozen, already checked board."""
import sys,math,time,json
from collections import Counter
from pathlib import Path
HOME=Path(__file__).resolve().parent
EX=HOME.parent/'support'
sys.path.insert(0,str(EX/'ten_ideas_1024/ramp'))
import ramp as rp
import audit as au
import skew as g
from ablation import vertical
from search import propose
from skew import require,read,write,sha


class Frozen(g.Index):
    def clashes(self,items,margin=.05):
        return super().clashes(items,margin)


def load_source(folder):
    path=folder/'routes_spatial.json' if folder.is_dir() else folder
    check=read(path.parent/'validation.json')
    require(check['experimental_geometry_pass'] and check['board_sha256']==sha(path),'source verification')
    board=read(path)
    require(sorted(x['route_id'] for x in board['routes'])==list(range(1,1025)),'source IDs')
    return board,sha(path)


def geometry(seq,key,family):
    if family=='ramp':return list(rp.spans(key,seq))
    return list(g.spatial_pieces(seq,key[:2]))


def turn_window(rid,ps,i,j,t):
    """Tangent intersection computed with the ACTUAL original radius."""
    prim=ps[t]['primitives']
    k=next(i for i,x in enumerate(prim) if x['kind']=='arc')
    if k==0 or k==len(prim)-1:return None
    a,p,b=prim[k-1:k+2]
    d=g.unit((*g.sub2(a['p1'],a['p0']),0.))
    e=g.unit((*g.sub2(b['p1'],b['p0']),0.))
    theta=abs(p['sweep'])
    if not 1e-4<theta<=g.HALF+1e-8:return None
    factor=math.tan(theta/2)
    u=(*ps[i]['start'],ps[i]['z0']) if i!=t else g.endpoints(ps[t])[0]
    v=(*ps[j]['end'],ps[j]['z1']) if j!=t else g.endpoints(ps[t])[1]
    corner=g.add((*p['p0'],0.),p['radius']*factor,d)
    left=g.dot(g.sub(corner,u),d)
    right=g.dot(g.sub(v,corner),e)
    if math.dist(g.add(u,left,d)[:2],corner[:2])>1e-7 or math.dist(g.add(v,-right,e)[:2],corner[:2])>1e-7:return None
    if abs(theta-g.HALF)<1e-10:angle,factor,side=90,1.,e
    else:angle,side=math.degrees(theta),g.unit(g.add(e,-g.dot(d,e),d))
    return g.Window(rid,i,t,j,u,v,corner,d,e,left,right,sum(map(g.length,ps[i:j+1])),angle,factor,side)


def regions(r,maximum):
    rid=r['route_id']
    ps=r['parts']
    bends=[sum(t['kind']=='arc' for t in x.get('primitives',[])) for x in ps]
    for i,x in enumerate(ps):
        if x['kind']!='transition':continue
        n=1
        turns=[]
        for j in range(i+1,len(ps)):
            y=ps[j]
            if y['kind']=='skew_turn':break
            if y['kind']=='flat':
                turns.extend([j]*bends[j])
                if len(turns)>1:break
                continue
            require(y['kind']=='transition','unexpected part')
            n+=1
            if n>maximum:break
            h=abs(y['z1']-x['z0'])
            if h>.450000001:continue
            if not turns:
                a,b=(*x['start'],x['z0']),(*y['end'],y['z1'])
                d=g.unit((*g.sub2(b,a),0.))
                if math.dist(d,(*x['direction'],0.))<1e-7:
                    yield (rid,i,j),n,(a,b,d),None
            if h==0:continue
            options=[(i,j,turns[0])] if turns else []
            if not turns:
                for direction in (-1,1):
                    k=i-1 if direction<0 else j+1
                    while 0<=k<len(ps) and ps[k]['kind']=='flat':
                        if bends[k]:
                            if bends[k]==1:options.append((min(i,k),max(j,k),k))
                            break
                        k+=direction
            for start,end,t in options:
                w=turn_window(rid,ps,start,end,t)
                if w:yield (rid,start,end),n,(w.start,w.end,w.d),w


def choices(index,key,pose,w,grid,deep):
    a,b,d=pose
    if w is None:
        if a[2]==b[2]:
            seq=[rp.line(a,b)]
            if not index.clashes(geometry(seq,key,'level')):yield 'level',seq
            return
        seq=rp.try_one(index,key,a,b,d,True,True)
        if seq:yield 'short',seq
        seq=rp.try_one(index,key,a,b,d,grid=grid)
        if seq:yield 'ramp',seq
    else:
        rs=[15.,15.2,15.7,16.,17.,20.,23.] if deep else [15.,15.7,17.,20.]
        angles=[90,60,45,30,24,20,15,10] if deep else [90,45,30,20,15]
        for r in reversed(rs):
            seq=vertical(w,index,r,prune=True,return_pieces=True)
            if seq and sum(map(g.length,seq))<=w.old_length+1e-8:
                yield 'corner_short',seq
                break
        winner=propose(index,w,angles,rs,Counter())
        if winner:yield 'inclined',winner['pieces']


def build(bank,grid,deep,maximum):
    routes=bank['routes']
    by={r['route_id']:r for r in routes}
    start=time.perf_counter()
    idx=Frozen(x for r in routes for x in au.expand(r))
    ws=sorted((w for r in routes for w in regions(r,maximum)),key=lambda z:z[-1] is not None)
    options=[]
    stats=Counter()
    for no,(key,num,pose,w) in enumerate(ws):
        if no%500==0:print(no,len(ws),len(options),round(time.perf_counter()-start,2),flush=True)
        rid,i,j=key
        stats['straight' if w is None else 'turn']+=1
        ps=by[rid]['parts'][i:j+1]
        old_len=sum(map(g.length,ps))
        old_dz=sum(abs(x['z1']-x['z0']) for x in ps if x['kind']=='transition')
        for family,seq in choices(idx,key,pose,w,grid,deep):
            gain=old_len-sum(map(g.length,seq))
            if gain<-1e-8:continue
            options.append(dict(id=len(options),route_id=rid,first=i,last=j,family=family,
                                lifts_saved=num-int(family!='level'),
                                vertical_saved_um=round(1000*(old_dz-abs(pose[1][2]-pose[0][2]))),
                                length_saved_mm=gain,pieces=seq))
    print(stats,Counter(x['family'] for x in options),round(time.perf_counter()-start,2),flush=True)
    return dict(grid=grid,deep=deep,maximum=maximum,windows=stats,options=options)


def run(source,out,grid=8,deep=False,maximum=8):
    board,sig=load_source(source)
    data=build(board,grid,deep,maximum)
    data['source_sha256']=sig
    out.mkdir(exist_ok=True,parents=True)
    write(out/'catalogue.json',data)
    return data


if __name__=='__main__':
    run(EX/'ten_ideas_1024/corridor/narrow',HOME/'narrow')
