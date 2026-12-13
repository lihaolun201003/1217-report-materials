"""Generate a standalone browser document from immutable 3-D route parts and budget rows.

The geometry-only preview never reads partial optical budgets. No library options
are selected here. The released viewer contains the actually accepted boards.
"""
from recipes import *
from collections import defaultdict,Counter
import argparse,base64,os,psutil
VIEWS=ROOT/'15_final_report'
XT=ROOT/'10_crosstalk_validation'
OPT=ROOT/'11_loss_aware_milp'
STAGING=S/'viewer_preview'
TEMPLATE=ROOT/'scripts'/'route-viewer.template.html'
KIND={'flat':0,'transition':1,'skew_turn':2,'through_ramp':3,'long_ramp':4}
COLUMNS=['total_db','lo_db','hi_db',*[k+'_db' for k in COMPS],
    'n_converged','n_candidate','n_proxy','n_unconverged','n_unresolved']
TITLE={'Z1778':'1778 · 几何最优','Z2177':'2177 · 弯中升降','Z2188':'2188 · 直段对照','Z8204':'8204 · 初代零交叉',
    'Z2170':'2170','Z2993':'2993','Z2015':'2015','variable_radius':'原可变半径','G4':'G4','G5':'G5','G6':'G6','G7':'G7'}
O_LABELS=['原几何解','固定升降 · 均值','固定升降 · 最差','自由升降 · 均值','自由升降 · 最差',
          '均值与最差','多目标','稳健']
def point(x):return [round(i*1e6) for i in x]
def packed_parts(r):
    """Units of coordinates are nm. Arc axes and angle are signed by the axis."""
    out=[];last=None;length=0.;parts=[]
    for i,p in enumerate(r['parts']):
        kind=KIND[p['kind']]
        if kind>1:parts.append(key(p))
        for a in unpack(p):
            u,v=a['start'],a['end']
            if last is None:out.append(point(u))
            else:assert math.dist(u,last)<1.e-7
            last=v
            q=[kind,*point(v)]
            if 'center' in a:
                c=a['center']
                if 'axis' in a:ax=a['axis']
                else:ax=unit(np.cross(np.subtract(u,c),np.subtract(v,c)))
                t=a['sweep_rad']
                assert t>0 and abs(math.hypot(*ax)-1.)<1.e-6
                length+=t*a['radius_mm']
                q.extend([*point(c),*(round(float(x),10) for x in ax),round(float(t),11)])
            else:length+=math.dist(u,v)
            out.append(q)
    assert length>0
    return [out,round(length,8),sum(p['kind']!='flat' for p in r['parts']),parts]

def contrasts(tag):
    path=XT/(tag+'_crosstalk.npz')
    if not path.exists():return None
    key=tag
    if tag=='O0':
        assert sha(OPT/'O0/routes_ramp.json')==sha(BOARDS['Z1778'])
        key='Z1778'
    m=XT/'modal/incident'/(key+'_h28w_power.npz')
    with np.load(path,allow_pickle=False) as a:
        assert not a['native_valid'].any() and np.isnan(a['native_power']).all()
        n=a['near_100um'].sum(axis=0)
        lo=np.min(np.where(a['near_100um'],a['gap_lo_um'],np.inf),axis=0)
        hi=np.min(np.where(a['near_100um'],a['gap_hi_um'],np.inf),axis=0)
        assert np.isfinite(lo).all() and (lo<=hi).all()
    px=np.full(1024,np.nan);count=[None]*1024
    if m.exists():
        with np.load(m,allow_pickle=False) as a:
            px=a['partial_inbound']
            count=a['partial_valid'].sum(axis=0).tolist()
            assert np.array_equal(np.isfinite(px),np.asarray(count)>0)
    return [[int(i),math.floor(float(l)*1.e4)/1.e4,math.ceil(float(h)*1.e4)/1.e4,c,round(10*math.log10(float(v)),5) if v>0 else None]
        for i,l,h,c,v in zip(n,lo,hi,count,px)]

def read_bill(path):
    out=defaultdict(dict)
    for r in cread(path):
        i=int(r['route_id']);tag=r['board'];sc=r['scope']
        assert 1<=i<=1024 and (i,sc) not in out[tag] and sc in api.SCOPES
        assert int(r['unknown_terms'])==0
        q=[float(r[k]) if k.endswith('_db') else int(r[k]) for k in COLUMNS]
        assert q[1]<=q[0]+1.e-10 and q[0]<=q[2]+1.e-10
        assert abs(q[0]-math.fsum(q[3:10]))<1.e-9
        assert sum(q[10:])==int(r['n_charged'])
        out[tag][i,sc]=[r['route_hash'],float(r['length_mm']),int(r['lifts']),int(r['crossing_events']),
                          [round(x,8) for x in q]]
    return out

def collect(preview=False,optimized=False):
    assert not (preview and optimized)
    release=None;bill={};keys=list(TITLE);provenance={};geometry=[];numbers={};names=dict(TITLE)
    if not preview:
        from board import require_accepted
        gate=require_accepted()
        release=api.verify_release()
        assert release==gate['release']
        bill=read_bill(ROOT/'per_route_loss.csv')
        provenance['per_route_loss.csv']=sha(ROOT/'per_route_loss.csv')
        assert set(keys)==set(bill)
    if optimized:
        from opt_catalogue import SETS,TAGS,STEPPED,CHECK,PEAK,tables,decode,CHOICE,BUDGET
        cache,chosen=tables()
        pool=decode()
        other=list(SETS)
        extra=OPT/'robust32/R4/solution.json'
        if extra.is_file():
            variants=jread(extra)['selected_indices']
            rows=cread(OPT/'candidate_costs.csv')
            cs=[j for j,r in enumerate(rows) if int(r['variant'])==variants[int(r['route_id'])-1]]
            assert len(cs)==1024
            chosen=dict(chosen);chosen['R4']=cs
            other.append('R4');names['R4']='R4 · 32 情景最小收益最大'
            provenance[extra.relative_to(ROOT).as_posix()]=sha(extra)
        for t in other:
            sub={}
            for j in chosen[t]:
                for scope in api.SCOPES:
                    r=cache[j][scope]
                    i=int(r['route_id'])
                    assert int(r['unknown_terms'])==0
                    q=[float(r[k]) if k.endswith('_db') else int(r[k]) for k in COLUMNS]
                    assert q[1]<=q[0]+1.e-10 and q[0]<=q[2]+1.e-10
                    assert abs(q[0]-math.fsum(q[3:10]))<1.e-9
                    assert sum(q[10:])==int(r['n_charged'])
                    sub[i,scope]=[r['route_hash'],float(r['length_mm']),int(r['lifts']),int(r['crossing_events']),
                                  [round(x,8) for x in q]]
            assert len(sub)==2048
            bill[t]=sub
        keys+=other
        names.update({t:f'{t} · {name}' for t,name in zip(other,O_LABELS)})
        names.update({t:f'{t} · {name}' for t,name in zip(TAGS,['全情景守峰','保留名义峰值','高分辨率守峰','完整数据守峰'])})
        names.update({t:t+' · 平面 F · '+O_LABELS[int(t[1])] for t in CHECK})
        names.update({t:'前沿 · '+t[1:]+' 次' for t in STEPPED})
        names.update({t:t+' · 峰值上限 '+('1.394421' if t[0]=='Q' else '1.414457')+' dB' for t in PEAK})
        for p in (CHOICE,BUDGET,OPT/'basis.json'):provenance[p.relative_to(ROOT).as_posix()]=sha(p)
    table={};xt={}
    def emit(tag,rr):
        rows=[]
        for j,r in enumerate(rr,1):
            assert r['route_id']==j
            digest=uid(r)
            if digest not in numbers:
                numbers[digest]=len(geometry)
                geometry.append(packed_parts(r))
            ix=numbers[digest];g=geometry[ix]
            if preview:
                rows.append([ix,None,None,None])
                continue
            x,y=(bill[tag][j,s] for s in api.SCOPES)
            assert x[:4]==y[:4] and x[0]==digest and abs(x[1]-g[1])<1.e-7 and x[2]==g[2],(tag,j)
            rows.append([ix,x[3],x[4],y[4]])
        assert len(rows)==1024
        table[tag]=rows
        if tag.startswith(('Z','O','R','E')) or tag in ('Q1779','P1779'):
            cx=contrasts(tag)
            if cx is not None:xt[tag]=cx
            if optimized and (tag.startswith(('O','R','E')) or tag in ('P1779','Q1779')):assert cx is not None
        print(tag,len(geometry),flush=True)
    for tag,rr in frozen():emit(tag,rr)
    if optimized:
        for t in other:emit(t,[pool[cache[j]['fund']['route_hash']] for j in chosen[t]])
    assert set(keys)==set(table)
    data=dict(release=release,columns=COLUMNS,geometry=geometry,table=table,keys=keys,names=names,xt=xt)
    v=json.dumps(data,separators=(',',':'),allow_nan=False,ensure_ascii=False).encode()
    zipped=gzip.compress(v,compresslevel=6,mtime=0)
    assert json.loads(gzip.decompress(zipped))==data
    payload=base64.b64encode(zipped).decode('ascii')
    proof=dict(release=release,inputs=provenance,components=COMPS,coordinates='nm, for rendering only',
         boards=len(table),unique_geometries=len(geometry),route_records=1024*len(table),power_rows=0 if preview else 2048*len(table),
         neighbor_sources=list(xt),decoded_bytes=len(v),compressed_bytes=len(zipped),data_sha256=sha(v))
    return payload,proof

def assemble(preview=False,optimized=False,cache=False):
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    stage=STAGING
    stage.mkdir(parents=True,exist_ok=True)
    if preview and cache:
        data=(stage/'data.txt').read_text()
        proof=jread(stage/'geometry.json')
    else:
        data,proof=collect(preview,optimized)
        if preview:
            (stage/'data.txt').write_text(data,encoding='ascii')
            jwrite(stage/'geometry.json',proof)
    if not TEMPLATE.is_file():
        assert preview
        print(proof);return
    src=TEMPLATE.read_text(encoding='utf-8')
    assert src.count('@@GZIP_DATA@@')==1
    dest=stage if preview else VIEWS
    path=dest/'route-viewer.html'
    path.write_text(src.replace('@@GZIP_DATA@@',data),encoding='utf-8',newline='\n')
    proof.update(template_sha256=sha(TEMPLATE),viewer_sha256=sha(path))
    jwrite(dest/'viewer_sources.json',proof)
    print(proof)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--geometry-preview',action='store_true')
    p.add_argument('--optimized',action='store_true')
    p.add_argument('--reuse-preview',action='store_true')
    a=p.parse_args()
    assemble(a.geometry_preview,a.optimized,a.reuse_preview)

