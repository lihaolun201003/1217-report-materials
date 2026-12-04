"""Longitudinal endpoint sensitivity for the two representative 512_E4 pairs."""
import actual_complex as a
import run_complex as m
import hashlib,json,numpy as np
from pathlib import Path
def main():
    events,rows=a.load()
    specs={'512_E4.43.5:0.205.3:0.0':[750.,2200.],'512_E4.278.2:2.498.6:0.0':[1000.,4000.]}
    modes=m.basis(.7); records=[]
    dep=hashlib.sha256(Path(__file__).read_bytes()+(m.HERE/'actual_complex.py').read_bytes()+(m.HERE/'run_complex.py').read_bytes()).hexdigest()+np.__version__+m.scipy.__version__
    for eid,lengths in specs.items():
        ref=next(r for r in m.read_csv(m.L/('transition_neighbour_coupling.csv' if '43.5:0' in eid else 'vertical_crossing_coupling.csv')) if r['case']==eid)
        paths=[m.L/ref['source_fine']]
        for req in lengths:
            c,coords=a.local(events[eid],rows,req);m.centers=coords
            sig=hashlib.sha256((dep+json.dumps(c,sort_keys=True)).encode()).hexdigest()
            path=m.HERE/'cases'/(c['id']+'_window_'+sig[:16]+'.json')
            if not path.exists():
                v=m.sim(c,.7,1.5,22.,False,*modes)
                v.update(input_sha256=sig,utc=m.utc(),numpy=np.__version__,scipy=m.scipy.__version__)
                m.dump(path,v)
            paths.append(path)
        for path in paths:
            v=json.loads(path.read_text());p,b=v['cross_00_pair_control']
            records.append(dict(id=eid,actual_length_um=v['geometry']['length'],launch_relative_um=v['geometry']['launch_plane_offset_um'],output_relative_um=v['geometry']['output_plane_offset_um'],pair_00=p,virtual_00=b,
               pair_over_virtual_db=10*np.log10(max(p,1e-300)/max(b,1e-300)),geometric_path_le100um=v['same_station_length_within_100um'],
               evidence='D',optical_effective_interaction_length_um=None,status='unresolved; window dependence and matched virtual-port background',source=str(path.relative_to(m.L)),wall_s=v['elapsed_seconds'],rss_mib=v['rss_mib'],free_gib=v['free_gib'],disk_free_gib=v['disk_free_gib']))
    m.write_csv(m.HERE/'longitudinal_window_sensitivity.csv',records)
    print(json.dumps(records),flush=True)
if __name__=='__main__':main()
