"""Secondary historical panels. Direct .mon/.ipf replay and file lineage.
The records concern forward scalar BPM, never absolute multi-port powers.
"""
from audit_common import *
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
from functools import lru_cache
PC=S/'03_real_geometry_simulations/planar_crossing'
TRACK=PC/'curvature_panel/native';Q=next(D.parent.glob('09_*'))
MODES={'fund':[1],'guided':[1,3,4],'window':[2]}
@lru_cache(maxsize=14)
def monitor(folder,digest):
    p=folder/'out.mon';assert sha(p)==digest
    with p.open(encoding='ascii')as f:
        h=[next(f).split(':',1)[1].split()for _ in range(5)]
        a=np.loadtxt(f,ndmin=2)
    assert h[0][:4]==list('1234') and h[1][:4]==list('1011') and h[2][:4]==['FILE_POWER','TOTAL_POWER','FILE_POWER','FILE_POWER']
    assert len(h[0])+1==a.shape[1]and a[0,0]==0 and np.isfinite(a).all() and min(np.diff(a[:,0]))>0
    return a
def endpoint(m,scope,i=-1):
    z=m[:,MODES[scope]].sum(axis=1)
    return z[i]/z[0]
def report(items,out):cwrite('scope/'+out+'.csv',items)
def replay_angles():
    rows0=cread(PC/'file_mode/bpm_native.csv');keys=set(r['reference_sha256']for r in rows0)
    straight=defaultdict(list)
    for r in rows(D/'readback/sp3d-native.csv.gz'):
        if r['observed_sha256']in keys and r['relative_path'].endswith('/out.mon'):
            straight[r['observed_sha256']].append((RAW/r['relative_path']).parent)
    assert keys==set(straight)
    results=[];by={}
    for r in rows0:
        k=r['reference_sha256'];candidates=straight[k]
        data=monitor(RAW/r['local_dir'],r['monitor_sha256']);ref=monitor(candidates[0],k);i=int(r['ref_row'])
        x=dict(tier=r['tier'],angle_deg=r['angle_deg'],monitor_sha=r['monitor_sha256'],reference_sha=k,source=r['local_dir'],
          reference_folders=[p.relative_to(RAW).as_posix() for p in candidates],input_fundamental=data[0,1],reference_input_fundamental=ref[0,1],
          reference_row=i,station_difference_um=data[-1,0]-ref[i,0],registered_monitor_rows=int(r['rows']),observed_rows=len(data),
          terminal_shape_disagreement_db=float(r['normalized_shape_fund_db']),field_monitor_scale_difference_db=float(r['field_monitor_fund_db']))
        assert abs(data[0,1]-float(r['input_fund']))<1e-12 and len(data)==int(r['rows'])
        for sc in MODES:
            p=endpoint(data,sc);v=endpoint(ref,sc,i);measured=-10*math.log10(p/v);expected=float(r[sc+'_db'])
            x[sc+'_recomputed_db']=measured;x[sc+'_archived_db']=expected;x[sc+'_difference_db']=measured-expected
        x['strict_incident_observed']=min(data[0,1],ref[0,1])>=.9995
        results.append(x);by[r['tier'],float(r['angle_deg'])]=x
    report(results,'spatial_straight_crossings_189')
    contrasts=[]
    for (g,a),x in by.items():
        if g=='M':continue
        base=by.get(('M'if g=='F'else 'F',a))
        if not base:continue
        for tag in MODES:
            d=x[tag+'_recomputed_db']-base[tag+'_recomputed_db']
            contrasts.append(dict(angle_deg=a,scope=tag,before=base['tier'],after=g,variation_db=d,within_005db=abs(d)<=.005))
    report(contrasts,'spatial_straight_crossing_checks')
    return results,contrasts
def replay_581():
    results=[]
    for r in rows(PC/'curved/event_581.csv'):
        a=monitor(RAW/r['raw'],r['pair_sha256']);c=monitor(RAW/r['control'],r['control_sha256'])
        assert np.array_equal(a[:,0],c[:,0])
        x={k:r[k]for k in ('source','route_id','curved','dx','dz','tilt','span','pair_sha256','control_sha256','raw','control')}
        x.update(actual_input_fund=a[0,1],reference_input=c[0,1],strict_incident_observed=min(a[0,1],c[0,1])>.9995)
        for sc in MODES:
            value=-10*math.log10(endpoint(a,sc)/endpoint(c,sc));x[sc+'_recomputed_db']=value;x[sc+'_difference_db']=value-float(r[sc+'_db'])
            v=a[:,MODES[sc]].sum(1);w=c[:,MODES[sc]].sum(1)
            x[sc+'_last_10um_span_db']=float(np.ptp((-10*np.log10((v/v[0])/(w/w[0])))[a[:,0]>float(r['expected_um'])-10]))
        results.append(x)
    report(results,'spatial_581_recheck_10')
    return results
def reproject():
    rows0=cread(TRACK/'ports.csv');groups=defaultdict(dict);ports=[];effects=[]
    group=lambda t:(t['tag'],t['dx'],t['dz'],t['span'])
    for r in rows0:
        folder=RAW/r['path'];v=monitor(folder,r['monitor_sha'])
        assert sha(folder/'out.fld')==r['field_sha']
        groups[group(r)][asbool(r['curved']),asbool(r['pair'])]=v
        expected=np.array([float(r[k])for k in ('fund_in','fund_end','total_end','oddx_end','oddy_end')])
        observed=np.r_[v[0,1],v[-1,1:5]]
        assert np.max(abs(expected-observed))<1e-12
        ports.append(dict(path=r['path'],monitor_hash=r['monitor_sha'],field_hash=r['field_sha'],tag=r['tag'],incident=r['incident'],
               input_fund=v[0,1],last_station_um=v[-1,0],max_raw_power_difference=np.max(abs(expected-observed))))
    for t in rows(TRACK/'response.csv'):
        g=groups[group(t)];assert len(g)==4
        x={k:t[k]for k in ('tag','dx','dz','span','incident','neighbor')}
        for sc in MODES:
            def calc(arc):return -10*math.log10(endpoint(g[arc,True],sc)/endpoint(g[arc,False],sc))
            a=calc(True);b=calc(False)
            x[sc+'_recomputed_db']=a-b;x[sc+'_arc_db']=a;x[sc+'_tangent_db']=b
            x[sc+'_difference_db']=a-b-float(t[sc+'_delta_db'])
        effects.append(x)
    report(ports,'spatial_curve_ports_48');report(effects,'spatial_curvature_quartets_12')
    return ports,effects
def index():
    sys.path.insert(0,str(Q))
    from p8_index import read_field
    prior={'j'+r['board']+'_'+r['event']+r['arm']:r for r in rows(PC/'curvature_panel/applicability.csv')}
    records=[]
    for t in rows(TRACK/'index.csv'):
        geom=prior[t['tag']];p=RAW/t['folder']/'out.ipf';assert sha(p)==t['ipf_sha256']
        x,y,n,z=read_field(p);f=(n.real-1.5)/.0065;k=int(t['arm']);theta=math.radians(float(geom['theta_deg']))
        phi=0 if k==1 else theta
        cur=float(geom['k1_um_inv'if k==1 else 'k2_aligned_um_inv']) if asbool(t['curved'])else 0.
        L=26/math.tan(abs(theta));z0=float(t['z_expected'])-L
        angle=math.asin(math.sin(phi)+cur*z0);a=(math.cos(phi)-math.cos(angle))/cur if cur else z0*math.tan(phi)
        assert abs(a-float(t['x_expected']))<1.e-6
        h=x[1]-x[0];xs=abs(x-a)<5.;core=f[:,xs]
        xc=float(np.sum(core*x[xs][None,:])/np.sum(core));w=float(np.median(core[abs(y)<2].sum(1))*h*math.cos(angle))
        height=float(np.median(f[:,abs(x-a)<2].sum(0))*(y[1]-y[0]))
        ok=max(abs(w-7),abs(height-7))<.003 and abs(xc-a)<.01 and abs(z-float(t['z_expected']))<.05
        records.append(dict(tag=t['tag'],curved=t['curved'],arm=k,path=t['folder'],ipf_sha=t['ipf_sha256'],
           x_expected_um=a,weighted_x_um=xc,normal_width_um=w,height_um=height,z_um=z,geometry_gate=ok,
           width_vs_archived_um=w-float(t['normal_width_um']),centroid_vs_archived_um=xc-float(t['x_actual'])))
    report(records,'spatial_curvature_index_32')
    return records
def vertical():
    out=[]
    for t in rows(S/'05_numerical_convergence/vertical_controls.csv'):
        pairs={}
        for k in ('straight','bend'):
            p=RAW/t[k+'_local'];pairs[k]=monitor(p,t[k+'_sha256'])
            assert sha(p/'out.fld')==t[k+'_field_sha256']
        a,b=pairs['bend'],pairs['straight']
        x=dict(id=t['id'],test=t['test'],bend=t['bend_local'],reference=t['straight_local'],grid=t['dx'],step=t['dz'],bend_z=a[-1,0],straight_z=b[-1,0],
           strict_incident_observed=min(a[0,1],b[0,1])>.9995)
        for sc in MODES:
            v=-10*math.log10(endpoint(a,sc)/endpoint(b,sc));x[sc+'_recomputed_db']=v;x[sc+'_difference_db']=v-float(t[sc+'_db'])
        out.append(x)
    report(out,'spatial_vertical_10');return out
def main():
    a,changes=replay_angles();b=replay_581();c,d=reproject();e=index();f=vertical()
    error=lambda v:float(max(abs(x[k+'_difference_db'])for x in v for k in MODES))
    out=dict(utc=utc(),file_mode=len(a),file_source_ok=sum(int(q['strict_incident_observed'])for q in a),angle_error_db=error(a),
       angle_counts=Counter(q['tier']for q in a),active_vs_finer=Counter(r['after']+'/'+r['scope']for r in changes if not r['within_005db']),
       event_581=len(b),e581_source_ok=sum(int(q['strict_incident_observed'])for q in b),event_581_error_db=error(b),
       restored_ports=len(c),quartets=len(d),quartet_error_db=error(d),section_count=len(e),section_geometry_pass=sum(int(q['geometry_gate'])for q in e),
       vertical_controls=len(f),vertical_error_db=error(f),absolute_directional_pairs_qualified=0)
    jwrite('scope/SPATIAL_ADDITIONAL_REPLAY.json',out);print(out)
if __name__=='__main__':main()
