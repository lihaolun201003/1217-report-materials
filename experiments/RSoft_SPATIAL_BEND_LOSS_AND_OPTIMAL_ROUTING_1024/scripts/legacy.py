"""Read the archived exact segment log for G4/variable/G5/G6/G7 and assert full chains."""
from spatial import *
import gzip
HIST=['G4','variable_radius','G5','G6','G7']
def archive():
    src=V/'archive/publication_replay/00_audit/REAL_GEOMETRY_REQUIREMENTS.csv.gz'
    out={name:[dict(route_id=i,parts=[]) for i in range(1,1025)] for name in HIST}
    with gzip.open(src,'rt',encoding='utf-8-sig') as f:
        for row in csv.DictReader(f):
            scheme=row['scheme']
            if scheme not in out or row['record_type'] not in {'line','arc','transition'}:continue
            r=out[scheme][int(row['route_a'])-1]; old=r['parts']
            data=json.loads(row['members'])
            if row['record_type']=='transition':
                assert data['kind']=='transition'
                assert abs(part_length(data)-float(row['length_mm']))<1.e-7
                old.append(data)
            else:
                h=float(row['z_a_mm'])
                if not old or old[-1]['kind']!='flat' or old[-1]['z_mm']!=h:
                    old.append(dict(kind='flat',z_mm=h,primitives=[]))
                old[-1]['primitives'].append(data)
    for n,rr in out.items():
        verified=jread(RF/'board_results/04_geometry_mapping'/f'{n}_geometry.json')['routes']
        for r in rr:
            v=verified[str(r['route_id'])]
            assert abs(sum(part_length(t) for t in r['parts'])-v['length_mm'])<1.e-7,(n,r['route_id'])
            assert [round(abs(t['z0']-t['z1'])*1000) for t in r['parts'] if t['kind']=='transition']==[round(abs(x[0])) for x in v['elevation']]
    return out
def old_boards():
    f=S/'old.json'
    if not f.exists():jwrite(f,archive(),None)
    return jread(f)
def old_budgets():
    with gzip.open(RC/'11_board_evaluation/route_budgets.csv.gz','rt',encoding='utf-8-sig') as f:
        return {(row['scheme'],int(row['route_id']),row['scope']):row for row in csv.DictReader(f)}
def planar_groups(r):
    for p in r['parts']:
        if p['kind']=='flat':
            for isarc,items in groupby(p['primitives'],key=lambda q:q['kind']=='arc'):
                if not isarc:continue
                group=[]
                for x in items:
                    sgn=math.copysign(1,x['sweep'])
                    k=sgn/x['radius']
                    L=abs(x['sweep'])*x['radius']
                    if group and abs(k-group[-1][1])<1e-13:
                        group[-1][0]+=L
                    else:group.append([L,k])
                yield group
def planar_inventory():
    samples=defaultdict(Counter)
    for name,rr in list(old_boards().items())+[(q,routes(p)) for q,p in BOARDS.items()]+[('LIB',[r for group in lib() for r,src in group])]:
        for r in rr:
            for group in planar_groups(r):
                label=tuple((round(L,9),round(k*math.copysign(1,group[0][1]),12)) for L,k in group)
                samples[label][name]+=1
    rows=[]
    for i,(key,counts) in enumerate(samples.items()):
        rows.append(dict(group_id=f'p{i}',n_arcs=len(key),sequence=key,total_length_mm=sum(v[0] for v in key),r_min=min(1/abs(v[1]) for v in key),
                         instances=sum(counts.values()),**counts))
    cwrite(G/'planar_domains.csv',rows)
    print('scope',len(rows),Counter(len(k) for k in samples),len({k for q in samples for l,k in q}))
    for name in [*HIST,*BOARDS,'LIB']:
        a=[r for r in rows if name in r];print(name,len(a),sum(r[name] for r in a),sum(r['total_length_mm']*r[name] for r in a))
if __name__=='__main__':planar_inventory()
