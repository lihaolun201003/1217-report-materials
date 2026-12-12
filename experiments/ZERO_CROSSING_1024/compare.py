"""Compare selected full boards with the last 2993-lift archive by route ID."""
from pathlib import Path
from collections import Counter
import argparse,csv,json,hashlib

HERE=Path(__file__).resolve().parent
OLD=HERE/'support'/'ten_ideas_1024/result'
def require(good,msg):
    if not good:raise ValueError(msg)
def summary(folder):
    v=json.loads((folder/'validation.json').read_text(encoding='utf-8'))
    fn=next(folder/k for k in ('routes_ramp.json','routes_spatial.json','routes_finish.json') if (folder/k).exists())
    require(hashlib.sha256(fn.read_bytes()).hexdigest()==v['board_sha256'],'board hash')
    require(v['same_plane_crossings']==v['clearance']['unresolved']==v['clearance']['violations']==0 and
            v['experimental_geometry_pass'],'invalid board')
    res={}
    with (folder/'routes.csv').open(encoding='utf-8-sig',newline='') as f:
        for x in csv.DictReader(f):
            i=int(x['route_id'])
            require(i not in res,'route id')
            z=round(float(x['total_abs_dz_mm'])*1000) if 'total_abs_dz_mm' in x else int(x['travel_um'])
            res[i]={'lifts':int(x['lifts']),'length_mm':float(x['length_mm']),'travel_um':z,
                    'reversals':int(x.get('reversals',x.get('turnbacks')))}
    require(sorted(res)==list(range(1,1025)),'coverage')
    hist=Counter(x['lifts'] for x in res.values())
    stats={k:sum(r[k] for r in res.values()) for k in res[1]}
    stats.update(lift_counts={str(k):hist[k] for k in sorted(hist)},board_sha256=v['board_sha256'],
                 max_lifts=max(hist),no_lift=hist[0],at_most_two=hist[0]+hist[2],crossings=0)
    require(hist[1]==0 and stats['lifts']==v['lifts'] and abs(stats['length_mm']-v['length_mm'])<1.e-6 and
            abs(stats['travel_um']*.001-v['total_abs_dz_mm'])<1.e-6,'metrics')
    return res,stats

def compare(folder,verify):
    prev,prior=summary(OLD)
    curr,after=summary(folder)
    rows=[]
    for i in sorted(prev):
        row=dict(route_id=i)
        for k in prev[i]:
            row['old_'+k]=prev[i][k];row[k]=curr[i][k];row['delta_'+k]=curr[i][k]-prev[i][k]
        rows.append(row)
    diff={}
    for k in prev[1]:
        delta=[r['delta_'+k] for r in rows]
        pos=sum(x>1.e-7 for x in delta);neg=sum(x<-1.e-7 for x in delta)
        diff[k]=dict(total_delta=sum(delta),increased=pos,unchanged=1024-neg-pos,decreased=neg,
                     largest_increase=max(delta),largest_increase_id=delta.index(max(delta))+1,
                     largest_decrease=min(delta),largest_decrease_id=delta.index(min(delta))+1)
    report=dict(baseline=prior,selected=after,difference=diff,
                excess_over_global_lower_bound=after['lifts']-1618,
                cost_of_fewer_direct_routes=2*(215-after['no_lift']),
                extra_lifts_beyond_first_pair=sum(max(0,r['lifts']-2) for r in rows))
    require(report['excess_over_global_lower_bound']==report['cost_of_fewer_direct_routes']+
            report['extra_lifts_beyond_first_pair'],'lower bound decomposition')
    fn=folder/'comparison.json';table=folder/'vs_2993.csv'
    if not verify:
        fn.write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
        with table.open('w',encoding='utf-8-sig',newline='') as f:
            w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    require(report==json.loads(fn.read_text(encoding='utf8')),'report')
    with table.open(encoding='utf-8-sig',newline='') as f:
        require(list(csv.DictReader(f))==[{k:str(v) for k,v in r.items()} for r in rows],'csv')
    print(json.dumps(report,indent=2))

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('folder',nargs='?',type=Path,default=HERE/'result')
    ap.add_argument('--verify',action='store_true')
    args=ap.parse_args()
    compare(args.folder,args.verify)
