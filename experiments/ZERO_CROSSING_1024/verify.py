"""Read-only, solver-free verification of the final board and the two different bounds."""
import argparse,csv,json,math,subprocess,sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/'master'))
import check
from solve import read, profile, expand, g, require
from compare import compare

def verify(folder):
    folder=folder.resolve()
    for name in ('corner','direct','fan','all_direct'):
        subprocess.run([sys.executable,'-B',str(HERE/f'proof/{name}.py'),'--check'],check=True,
                       cwd=HERE,stdout=subprocess.DEVNULL)
    lower=read(HERE/'proof/certificate.json')['min_lifts']
    require(lower==1618,'lower bound')
    print('Universal lower bound',lower,flush=True)
    check.check(folder)
    v=read(folder/'validation.json')
    ref={r['route_id']:r for r in read(g.BASEFILE)['routes']}
    raw=read(folder/'routes_ramp.json')
    with (folder/'routes.csv').open(encoding='utf-8-sig',newline='') as f: table=list(csv.DictReader(f))
    require(len(ref)==len(raw['routes'])==len(table)==1024,'coverage')
    stats=[]
    for i,(r,row) in enumerate(zip(raw['routes'],table),1):
        require(i==r['route_id']==int(row['route_id']),'net order')
        m=profile(r,list(expand(r)),ref[i])
        for k,x in m.items():require(math.isclose(x,float(row[k]),abs_tol=1e-8),('row',i,k))
        stats.append(m)
    for k in ('lifts','length_mm','total_abs_dz_mm','turnbacks','total_turning_rad','skew_lifts','long_ramps'):
        require(math.isclose(sum(m[k] for m in stats),v[k],abs_tol=1e-7),k)
    require(v['max_route_lifts']==max(m['lifts'] for m in stats) and
            v['at_most_two']==sum(m['lifts']<=2 for m in stats) and
            v['no_lift']==sum(m['lifts']==0 for m in stats),'distribution')
    require(v.get('through_ramps',0)==sum(p['kind']=='through_ramp' for r in raw['routes'] for p in r['parts']),'ramps')
    require(v['experimental_geometry_pass'] and v['min_radius_mm']>=15-1.e-7 and
            v['routes']==1024 and v['port_poses']==2048 and v['distinct_levels']==20 and
            not v['optical_loss_evaluated'] and not v['g3_compatible'],'physical scope')
    require(v['lifts']>=lower and v['same_plane_crossings']==v['clearance']['violations']==v['clearance']['unresolved']==0,'clearance')
    compare(folder,True)
    print('Verified. General lift interval [%d, %d], finite library optimum %d.'%(lower,v['lifts'],v['lifts']))

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path,nargs='?',default=HERE/'result')
    verify(p.parse_args().folder)
