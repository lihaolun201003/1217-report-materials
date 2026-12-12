"""Compare the target board directly against the 8204 input, down to each bent ramp."""
import sys,csv
from pathlib import Path
import board as b
from figure import direction_change,ARC
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'turns'))
from run import bracket,Frozen,local_path

def main():
    f=ROOT/'study/A'
    d=f/'result'
    target=f/'target'
    before=b.native(b.BASE)
    ref=b.read(d/'control/routes_ramp.json')['routes']
    after=b.read(target/'routes_ramp.json')['routes']
    report=b.read(target/'validation.json')
    b.require(b.sha(target/'routes_ramp.json')==report['board_sha256'],'target hash')
    _,audit=b.audit(after,before)
    for k in ['routes','port_poses','lifts','total_abs_dz_mm','length_mm','clearance','min_3d_radius_mm']:
        b.require(audit[k]==report[k],k)
    audit.update(input_sha256=b.sha(b.BASE),target_sha256=report['board_sha256'])
    b.write(ROOT/'audit.json',audit)
    bank=b.read(d/'catalogue.json')
    idx=Frozen(p for r in after for p in b.expand(r))
    keys=set(report['selected'])-set(b.read(d/'control/validation.json')['selected'])
    rows=[]
    for k in sorted(keys):
        o=bank['options'][k]
        rid=o['route_id']
        route=after[rid-1]
        spans=local_path(o)
        turn=[s for s in spans if s.tag[-1] in ARC]
        b.require(len(o['parts'])==1 and o['parts'][0] in route['parts'] and turn,'real tilted arc')
        control=ref[rid-1]
        c=b.profile(control,list(b.expand(control)),before[rid-1])
        t=b.profile(route,list(b.expand(route)),before[rid-1])
        b.require(c['lifts']-t['lifts']==o['lifts_saved']==1,'paired lift gain')
        b.require(abs(c['total_abs_dz_mm']-t['total_abs_dz_mm'])<1.e-7,'vertical travel')
        w=next(x for x in bank['windows'] if all(o[y]==x[y] for y in ['route_id','first','last']))
        b.require(w['open_turn'] and not w['control'] and w['original_lifts']==2,'paired window')
        rows.append(dict(route_id=rid,option_id=k,method=o['family'],before_route_lifts=c['lifts'],
                         after_route_lifts=t['lifts'],local_lifts_before=w['original_lifts'],local_lifts_after=1,
                         local_signed_dz_um=w['signed_dz_um'],bend_abs_dz_um=o['turning_height_um'],
                         projected_bend_deg=round(direction_change(turn),5),bend_length_mm=round(o['turning_length_mm'],6),
                         shorter_by_mm=round(o['length_saved_mm'],6),**bracket(idx,spans)))
    b.require(len(rows)==report['simultaneous_turns']==len(set(x['route_id'] for x in rows)),'paired routes')
    with (ROOT/'bends.csv').open('w',encoding='utf-8-sig',newline='') as fp:
        writer=csv.DictWriter(fp,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print('Direct endpoint audit passed;',len(rows),'different routes with curved lifts.')

if __name__=='__main__':main()
