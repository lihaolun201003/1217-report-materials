"""Pair the two scope records at each directional charge. No XT is inferred."""
from common import *
import gzip,io,bisect,itertools
from collections import defaultdict,Counter
D=ROOT/'03_real_geometry_simulations/planar_crossing'
DB=ROOT/'08_optical_database_v3/RSoft_7um_1310nm_OpticalDB_v3.0'
J=V/'J_real_geometry_crossing'
SOURCE=RC/'11_board_evaluation/event_model_overlay.csv.gz'
SCOPES=['fund','guided']
BOARDS=['G4','variable_radius','G5','G6','G7']
BUCKETS=['[5,10]','(10,20]','(20,40)','[40,90]']
def band(a):return BUCKETS[0 if a<=10. else 1 if a<=20. else 2 if a<40. else 3]
def trace():
    nodes=cread(D/'file_mode/node_validation.csv')
    nd={(r['scope'],float(r['angle_deg'])):r for r in nodes}
    kn=sorted(set(a for s,a in nd))
    assert len(nd)==150==2*len(kn)
    geo={(r['scheme'],int(r['event_id'])):r for r in cread(J/'geometry_inventory.csv')}
    directed={};incidence=defaultdict(list);scheme=defaultdict(list)
    with gzip.open(SOURCE,'rt',encoding='utf-8-sig') as f:
        for row in csv.DictReader(f):
            b=row['scheme'];eid=int(row['event_id']);i=int(row['source_route']);j=int(row['destination_route'])
            a=float(row['angle_deg']);sc=row['scope']
            h=bisect.bisect_left(kn,a)
            hi=kn[h];lo=hi if hi==a else kn[h-1]
            assert lo<=a<=hi
            lam=(a-lo)/(hi-lo) if hi>lo else 0.
            r=dict(board=b,event=eid,source=i,neighbor=j,branch=row['branch'],shape=row['structure'],
                   charge_angle_deg=a,bin=band(a),left_deg=lo,right_deg=hi,fraction=lam)
            if (b,eid) in geo:
                orig=geo[b,eid]
                arm='a' if int(orig['a_route_id'])==i else 'b';other='b' if arm=='a' else 'a'
                assert orig[other+'_route_id']==str(j) and int(orig[arm+'_route_id'])==i
                assert abs(float(orig['angle_deg'])-a)<5.01e-7
                assert orig['structure_audit_unordered']==r['shape'] and orig['frozen_branch']==r['branch']
                r.update(arc_angle_deg=orig['angle_deg'],source_arm=arm,ordered=orig[arm+'_kind']+'_'+orig[other+'_kind'],
                  source_k_mm_inv=orig[arm+'_kappa_native_mm_inv'],aligned_neighbor_k_mm_inv=int(orig['orientation_b_aligned'])*float(orig[other+'_kappa_native_mm_inv']),
                  station_mm=orig[arm+'_station_mm'],joint_um=orig[arm+'_nearest_joint_um'])
            key=b,eid,i
            if key in directed:assert r.items()<=directed[key].items()
            q=directed.setdefault(key,r)
            assert sc+'_db' not in q
            lv,hv=[float(nd[sc,v]['through_db']) for v in (lo,hi)]
            q.update({sc+'_db':(1-lam)*lv+lam*hv,sc+'_legacy_substitute_db':row['v2_substitute_db']})
            if sc=='fund':
                incidence[b,eid].append((i,j,a));scheme[b,i].append(q)
    assert len(directed)==31232 and len(incidence)==15616
    for z in incidence.values():
        assert len(z)==2 and z[0]==(z[1][1],z[1][0],z[1][2])
    check=cread(DB/'frozen_crossings.csv')
    residual=[]
    for r in check:
        p=scheme[r['board'],int(r['route_id'])]
        assert len(p)==int(r['events'])
        for sc in SCOPES:
            residual.append(abs(math.fsum(t[sc+'_db'] for t in p)-float(r[sc+'_db'])))
    assert len(check)==5120 and max(residual)<1e-12
    rows=[directed[k] for k in sorted(directed)]
    out=D/'event_charges.csv.gz'
    with out.open('wb') as stream,gzip.GzipFile(filename='',fileobj=stream,mode='wb',mtime=0) as z,io.TextIOWrapper(z,encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)),lineterminator='\n')
        w.writeheader();w.writerows(rows)
    summary=[]
    for b in BOARDS:
        specs=[r for r in rows if r['board']==b]
        for cat in ['shape','bin','branch','total']:
            for x in (BUCKETS if cat=='bin' else sorted({r.get(cat,'all') for r in specs})):
                v=[r for r in specs if r.get(cat,'all')==x]
                assert len(v)%2==0
                t=dict(board=b,dimension=cat,level=x,physical_events=len(v)//2,directed_events=len(v),
                       node_charges=sum(r['left_deg']==r['right_deg'] for r in v))
                for sc in SCOPES:
                    loss=[r[sc+'_db'] for r in v]
                    t[sc+'_db_per_channel']=math.fsum(loss)/1024
                    t[sc+'_share']=math.fsum(loss)/math.fsum(r[sc+'_db'] for r in specs)
                    t[sc+'_db_per_incidence']=np.mean(loss) if loss else None
                summary.append(t)
                if cat in ('total','bin'):print(b,x,len(v)//2,round(t['fund_db_per_channel'],6),round(t['fund_share'],4))
    cwrite(D/'event_groups.csv',summary)
    jwrite(D/'event_closure.json',dict(legacy_sha256=sha(SOURCE),node_sha256=sha(D/'file_mode/node_validation.csv'),
        frozen_sha256=sha(DB/'frozen_crossings.csv'),trace_sha256=sha(out),physical_events=len(incidence),
        directed_events=len(rows),paired_scope_records=len(rows)*2,source_geometry_linked=len(geo),max_charge_error_db=max(residual)))
if __name__=='__main__':trace()
