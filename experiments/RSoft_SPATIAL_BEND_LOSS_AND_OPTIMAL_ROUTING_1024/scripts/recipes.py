"""One loss recipe per frozen route or library option; there are no fitted costs here."""
from legacy import *
from bisect import bisect_left
import io
DB=ROOT/'08_optical_database_v3'/'RSoft_7um_1310nm_OpticalDB_v3.0'
sys.path.insert(0,str(DB))
import optical_model as api
OUT=ROOT/'09_board_evaluation'
COMPS=['propagation','planar_bend','vertical_transition','skew_turn','through_ramp','long_ramp','crossing']
RATES={float(a['radius_mm']):float(a['max_abs_computed_db_per_cm']) for a in cread(RF/'optical_database'/'planar_bending_loss.csv')}
RADII=sorted(RATES)

def old_envelope(R,L):
    # v1 rate is a radiation envelope only. No endpoint mismatch term.
    j=bisect_left(RADII,R)
    if R in RATES:return RATES[R]*L/10
    if not 0<j<len(RADII):return math.nan
    return max(RATES[RADII[j-1]],RATES[RADII[j]])*L/10
@lru_cache(maxsize=1)
def planar_index():
    table={tuple(map(tuple,json.loads(row['sequence']))):row['group_id'] for row in cread(G/'planar_domains.csv')}
    assert len(table)==13414
    return table

def recipe(tag,r,variant=-1,index=-1):
    parts=r['parts']
    b=[];c=[];s=[]; lifts=0; ang=0; tot=[]; arcs=0
    for q in planar_groups(r):
        b.append(planar_index()[api.planar_key(q)])
        arcs+=len(q)
    rad=[]
    for p in parts:
        kind=p['kind']
        L=part_length(p)
        assert math.isfinite(L) and L>0
        tot.append(L)
        if kind=='flat':
            for q in p['primitives']:
                if q['kind']=='arc':
                    R=q['radius']
                    l=R*abs(q['sweep'])
                    rad.append(old_envelope(R,l));ang+=math.degrees(abs(q['sweep']))
            continue
        lifts+=1
        if kind=='transition':
            h=abs(p['z0']-p['z1'])*1000.
            assert abs(h-round(h))<1.e-5 and abs(p['radius_mm']-15)<1.e-8
            c.append('V'+str(round(h)))
        elif kind in ['through_ramp','skew_turn','long_ramp']:
            s.append([kind,key(p)])
        else:raise KeyError(kind)
    return dict(board=tag,route_id=r['route_id'],variant=variant,index=index,route_hash=uid(r),length_mm=math.fsum(tot),lifts=lifts,
        planar_ids=b,vertical_ids=c,special=s,planar_v1_envelope_db=math.fsum(rad),
        n_planar_blocks=len(b),n_planar_arcs_after_merge=arcs,planar_abs_angle_deg=ang)

def frozen():
    old=old_boards()
    for tag in [*HIST,*BOARDS]:
        rr=old[tag] if tag in old else routes(BOARDS[tag])
        yield tag,rr
def record():
    # Expose the full part digest even though short IDs are used as file keys.
    src={}; table=[];old=old_budgets()
    maps={x['id']:x for x in cread(G/'structures.csv')}
    def note(r):
        for p in r['parts']:
            if p['kind'] not in ['flat','transition']:
                v=uid(p);assert key(p)==v[:20] and maps[key(p)]['kind']==p['kind']
                if key(p) in src:assert src[key(p)]==v
                src[key(p)]=v
    for tag,rr in frozen():
        g=[]
        for r in rr:
            q=recipe(tag,r);note(r)
            if tag in HIST:
                p=old[tag,r['route_id'],'fund']
                assert abs(q['length_mm']-float(p['length_mm']))<1.e-7
                assert abs(q['planar_v1_envelope_db']-float(p['planar_radiation_envelope_db']))<1.e-9,(q,p['planar_radiation_envelope_db'])
            g.append(q)
        table.extend(g)
        print(tag,len(g),round(sum(q['length_mm'] for q in g),4),sum(q['lifts'] for q in g),flush=True)
    known=cread(G/'route_library.csv')
    for i,group in enumerate(lib()):
        for j,(r,srcs) in enumerate(group):
            idx=len(table)-12*1024
            q=recipe('LIB',r,j,idx)
            note(r)
            v=known[idx]
            assert int(v['index'])==idx and int(v['variant'])==j and int(v['route_id'])==i+1 and q['route_hash']==v['route_hash']
            table.append(q)
    # Remaining special instances come from the other history inputs.
    for path in catalog().values():
        for r in routes(path):note(r)
    assert set(src)=={k for k in maps if maps[k]['kind']!='traditional'}
    assert len(table)==12*1024+9427
    jwrite(G/'spatial_hashes.json',src)
    cols=list(table[0])
    with (G/'route_recipes.csv.gz').open('wb') as binary:
        with gzip.GzipFile(fileobj=binary,mode='wb',filename='',mtime=0) as raw,io.TextIOWrapper(raw,encoding='utf-8',newline='') as f:
            w=csv.DictWriter(f,cols,lineterminator='\n');w.writeheader()
            for r in table:w.writerow({k:json.dumps(v,separators=(',',':')) if isinstance(v,list) else v for k,v in r.items()})
    print('recorded',len(table),'distinct special',len(src),'legacy R envelope outside support',sum(not math.isfinite(r['planar_v1_envelope_db']) for r in table),flush=True)
def read_recipes(tags=None):
    with gzip.open(G/'route_recipes.csv.gz','rt',encoding='utf-8',newline='') as f:
        for r in csv.DictReader(f):
            if tags is not None and r['board'] not in tags:continue
            for k in ['special','vertical_ids','planar_ids']:r[k]=json.loads(r[k])
            for k in ['variant','index','route_id','lifts','n_planar_blocks','n_planar_arcs_after_merge']:r[k]=int(r[k])
            for k in ['length_mm','planar_abs_angle_deg','planar_v1_envelope_db']:r[k]=float(r[k])
            yield r
if __name__=='__main__':record()

