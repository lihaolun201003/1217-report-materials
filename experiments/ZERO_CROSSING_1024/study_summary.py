"""Create or verify the stage table in the report, using the published data."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from compare import summary, require

HERE=Path(__file__).resolve().parent
STAGES=('support/ten_ideas_1024/result','runs/epsilon','runs/s1','runs/s2',
        'master/core','master/hybrid','master/large','master/newest','master/slim','result')

def read(path):
    return json.loads(path.read_text(encoding='utf-8-sig'))

def row(name,file,events,counts,travel,length):
    require(len(counts)==1024 and 1 not in counts, name)
    return dict(stage=name,geometry=file,channels=len(counts),same_plane_crossings=events,
                lifts=sum(counts),no_lift=counts.count(0),at_most_two=sum(x<=2 for x in counts),
                max_route_lifts=max(counts),total_abs_dz_mm=f'{travel:.3f}',length_mm=f'{length:.6f}',
                sha256=hashlib.sha256((HERE/file).read_bytes()).hexdigest())

def native(name,directory):
    file=directory+'/routes_l3d.json'
    data=read(HERE/file)['routes']
    counts=[sum(t['kind']=='transition' for t in r['parts']) for r in data]
    require(counts==[r['n_transitions'] for r in data],file)
    travel=sum(abs(x['z1']-x['z0']) for r in data for x in r['parts'] if x['kind']=='transition')
    length=sum(r['length_mm'] for r in data)
    if name=='variable_radius':
        report=read(HERE/directory/'raw_replay.json')
        events=report['events']
        require(abs(length-report['total_length_mm'])<1e-6 and events==1266,file)
    else:
        report=read(HERE/directory/'clearance.json')
        require(report['clearance_pass'] and report['geometry_sha256']==hashlib.sha256((HERE/file).read_bytes()).hexdigest(),file)
        events=0
    return row(name,file,events,counts,travel,length)

def make():
    rows=[native('variable_radius','../LOSS_AWARE_NATIVE_3D_ROUTING_1024/00_baseline_audit/variable_radius'),
          native('zero_crossing_native','support/zero_crossing_1024/result')]
    for name in STAGES:
        routes,stats=summary(HERE/name)
        filename='routes_spatial.json' if name.startswith('runs/') else 'routes_ramp.json'
        rows.append(row(name,name+'/'+filename,stats['crossings'],[r['lifts'] for r in routes.values()],
                        stats['travel_um']/1000,stats['length_mm']))
    stream=io.StringIO(newline='')
    writer=csv.DictWriter(stream,fieldnames=rows[0],lineterminator='\n')
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue().encode('utf8')

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--check',action='store_true')
    path=HERE/'study_summary.csv'
    data=make()
    if cli.parse_args().check:
        require(path.read_bytes()==data,'summary table mismatch')
    else:
        path.write_bytes(data)
    print('Verified',path.name)
