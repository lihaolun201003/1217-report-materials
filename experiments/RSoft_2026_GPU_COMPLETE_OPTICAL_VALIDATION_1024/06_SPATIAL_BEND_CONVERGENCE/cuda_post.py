"""Read-only reduction of the scheduled CUDA pilots and full independent route tests."""
from aggregate import *
from ruler_post import T,components
from cuda_route import C,J,REQUIRED
from itertools import product
import numpy as np
def db(x,y=1):return -10.*math.log10(float(x)/float(y))
def wrap(x):return (x+180)%360-180
def checked(k,d,m):
    assert m['id']==k and m['state']=='COMPLETED' and not m['missing'] and m['rc']==0
    r=load(d/'receipt.json');u=load(d/'device.json')
    assert m['outputs']['receipt.json']==sha(d/'receipt.json')
    assert r['actual_complex']==u['dtype']=='complex128' and not u['tf32'] and u['graph']
    assert r['backend']=='CUDA' and u['source']==sha(P/'cuda_bpm.py') and u['definition']==sha(V/'scripts/field.py')
    assert all(sha(d/name)==v for name,v in r['outputs'].items())
    assert r['outputs']['input.json']==m['inputs']['input.json']
    assert all(m['outputs'][name]==r['outputs'][name] for name in ('trajectory.npz','device.json','answer.json'))
    return r,u
def timing(k,m,r,u):
    return dict(id=k,process_s=m['elapsed'],compute_s=u['wall_propagation_s'],event_s=u['gpu_event_s'],
           setup_s=u['setup_s'],host_rss_MiB=m.get('max_rss_mib'),peak_tensor_reserved_MiB=u['peak_reserved_MiB'],
           n=u['n'],paired_steps=r['paired_steps'],stations=r['stations'],actual_dtype=u['dtype'],
           device=u['card'],torch=u['torch'],cuda=u['cuda_version'],graph_period=u['period'],
           halfsteps_fractional=u['fractional_endpoints'],maximum_growth=u['max_sampled_gain'],
           peak_guide_minus_window=u['max_observed_guide_minus_window'],start_epoch=m['start'],end_epoch=m['end'],
           field_definition=u['definition'],kernel=u['source'])
def probes(done):
    rows=[];sci=[]
    for tag in REQUIRED:
        k='bfit_cuda_check_'+tag
        if k not in done:continue
        d,m=done[k];r,u=checked(k,d,m)
        assert r['status']=='PASS' and all(v<=r['limits'][name] for name,v in r['errors'].items())
        src,ref=done[r['host']]
        assert ref['elapsed']==r['host_elapsed_s']
        assert all(sha(src/name)==v for name,v in r['source_sha'].items())
        path=(d/'receipt.json').relative_to(R).as_posix()
        rows.append(dict(**timing(k,m,r,u),host_id=r['host'],host_elapsed_s=ref['elapsed'],host_compute_s=r['host_compute_s'],
                host_cpu_s=ref.get('cpu_seconds'),wall_ratio=ref['elapsed']/m['elapsed'],**r['errors'],evidence=path))
        sci.append(dict(id=k,status='PARTIALLY_VALIDATED',evidence=path,
                 reason='CUDA 复双精度与 CPU 归档的同输入同端面复算，包括沿程模式复振幅、末面复场及直导。只验证后端一致性。'))
    if rows:
        table(C/'checks.csv',rows);table(P/'cuda_check.science.csv',sci)
    return rows
def summarize(q,X,Y,gauge,seq,identity):
    x=X[:,0];assert np.array_equal(X[:,:2],Y[:,:2])
    vals=np.column_stack([X[:,2],X[:,2:5].sum(axis=1),X[:,5]])
    ref=np.column_stack([Y[:,2],Y[:,2:5].sum(axis=1),Y[:,5]])
    assert (vals>0).all() and (ref>0).all()
    tra=-10*np.log10(vals/ref)
    assert max(abs(q[sc+'_db']-tra[-1,i]) for i,sc in enumerate(('fund','guided','window')))<1.e-9
    coeff=(X[:,6:9]+1j*X[:,9:12])*gauge[None,:]
    assert np.max(abs(abs(coeff)**2-X[:,2:5]))<1.e-9
    phase=np.angle(coeff[:,1:]*coeff[:,0,None].conj(),deg=True)
    samples=[];trend=[]
    edge=x[0]+100.
    for j,(L,kx,ky) in enumerate(seq):
        start=np.searchsorted(x,edge-1e-6);end=np.searchsorted(x,edge+L-1.e-6)
        assert abs(x[start]-edge)<1.e-6 and abs(x[end]-edge-L)<1.e-6
        data=dict(**identity,segment=j,L_um=L,begin_z_um=x[start],end_z_um=x[end],kx=kx,ky=ky,
               fund_in=vals[start,0],fund_out=vals[end,0],guided_in=vals[start,1],guided_out=vals[end,1],
               window_in=vals[start,2],window_out=vals[end,2],raw_fund_db=db(vals[end,0],vals[start,0]),
               raw_guided_db=db(vals[end,1],vals[start,1]),odd_peak=np.max(vals[start:end+1,1]-vals[start:end+1,0]))
        for axis,c in [('X',0),('Y',1)]:
            p=X[start:end+1,3+c];ph=phase[start:end+1,c]
            data.update({f'odd{axis}_in':p[0],f'odd{axis}_out':p[-1],f'phase_{axis}_in_deg':ph[0] if p[0]>1e-6 else None,
                         f'phase_{axis}_out_deg':ph[-1] if p[-1]>1e-6 else None})
            if math.hypot(kx,ky)>1e-14 or L<2000 or p.min()<1e-5 or len(p)<30:continue
            dep=np.rad2deg(np.unwrap(np.deg2rad(ph)));z=x[start:end+1]-edge
            slope,inter=np.polyfit(z,dep,1)
            trend.append(dict(**identity,segment=j,axis=axis,length_um=L,samples=len(p),min_power=float(p.min()),
                 slope_deg_um=slope,beat_um=360/abs(slope),advance_deg=L*slope,
                 input_deg=ph[0],output_deg=ph[-1],model_rms_deg=np.sqrt(np.mean((dep-z*slope-inter)**2))))
        samples.append(data);edge+=L
    output=np.flatnonzero(x>=edge-1.e-6);assert len(output)>=3
    ranges=np.ptp(tra[output],axis=0)
    endrow=dict(max_odd=float(np.max(vals[:,1]-vals[:,0])),end_odd_X=X[-1,3],end_odd_Y=X[-1,4],
          end_phase_X_deg=phase[-1,0] if X[-1,3]>1e-6 else None,end_phase_Y_deg=phase[-1,1] if X[-1,4]>1e-6 else None,
          range_fund_db=ranges[0],range_guided_db=ranges[1],range_window_db=ranges[2],monitor_samples=len(output))
    return samples,trend,endrow
def update(_,done):
    checks=probes(done)
    if len(checks)<2:return
    jobs={k:v for k,v in done.items() if k.startswith('bfit_cuda_route_')}
    if not jobs:return
    raw=readq(T/'observations.csv');history=readq(B/'section_evolution.csv')
    ids={(r['monitor_sha256'],int(r['segment'])):r for r in history}
    source=J/'processed.json'
    stamp=dict(post=sha(Path(__file__)),legacy=sha(T/'observations.csv'),sections=sha(B/'section_evolution.csv'),
               controls=sha(C/'checks.csv'),jobs={k:v[1]['outputs'] for k,v in jobs.items()})
    if source.is_file() and load(source)==stamp and (J/'readings.csv').exists():return
    readings=[];runtimes=[];slopes=[];sections=[];contrasts=[];sci=[];error=[];phase=[]
    for k,(d,m) in sorted(jobs.items()):
        r,u=checked(k,d,m);job=load(d/'input.json');result=load(d/'answer.json')
        assert r['physical_key']==job['identity'] and r['nominal_z_um']==job['nominal_z_um']
        name,i,t=job['label'].split('_')
        assert name in ('O0','O1','O2','Z1778','Z2177','Z2188')
        common=dict(id=k,board=name,route_id=i,grid=t,geometry=r['geometry'],sequence=r['sequence'])
        evidence=(d/'trajectory.npz').relative_to(R).as_posix()
        with np.load(d/'trajectory.npz',allow_pickle=False) as f:
            q,tr,z=summarize(result,f['trace'],f['reference'],f['gauge_to_native'],job['seq'],common)
        runtimes.append(timing(k,m,r,u));sections.extend(q);slopes.extend(tr)
        for sc in SC:
            loss=result[sc+'_db']
            a=dict(**common,scope=sc,excess_db=loss,propagation_db=result['propagation_db'],
                total_db=loss+result['propagation_db'],device_raw_db=db(result['sample'][sc]),
                ruler_db=db(result['reference'][sc]),nominal_um=job['nominal_z_um'],**z,
                spatial_basis_overlap=result['minimum_basis_overlap'],readout_screen=z['range_'+sc+'_db']<=EPS,
                evidence=evidence,trajectory_sha=r['outputs']['trajectory.npz'])
            readings.append(a)
            for old in raw:
                if old['model']!='fixed' or old['geometry_sha']!=r['geometry'] or old['grid']!=t or old['scope']!=sc:continue
                o=dict(**common,scope=sc,native_release=old['version'],native_monitor=old['monitor_sha'],
                     cuda_excess_db=loss,native_excess_db=old['native_excess_db'],z_rounding_um=job['nominal_z_um']-float(old['native_z_um']),
                     native_readout=old['metering_ok'],cuda_readout=a['readout_screen'],
                     **components(loss-float(old['native_excess_db']),a['device_raw_db']-float(old['raw_db']),
                       float(old['straight_db'])-a['ruler_db'],-float(old['normalization_db'])))
                error.append(o)
                if sc!='fund':continue
                for v in tr:
                    entry=ids.get((old['monitor_sha'],v['segment']))
                    if not entry:continue
                    axis=v['axis'];native=val(entry,'odd'+axis+'_slope_deg_per_um')
                    if native is None:continue
                    delta=v['length_um']*(v['slope_deg_um']-native)
                    phase.append(dict(**v,native_version=old['version'],native_monitor=old['monitor_sha'],
                         native_slope_deg_um=native,native_beat_um=360/abs(native),delta_advance_deg=delta,
                         delta_wrapped_deg=wrap(delta),native_fit_rms_deg=entry['odd'+axis+'_phase_fit_rms_deg']))
        sci.append(dict(id=k,status='PARTIALLY_VALIDATED' if max(z['range_fund_db'],z['range_guided_db'])<=EPS else 'UNCONVERGED',
            evidence=evidence,reason='独立标量复双精度全程传播。出口面读出极差逐项列出。原生方法的参考波数、端点取整与边界不同。'))
    for sc in SC:
        by={(v['board'],v['route_id'],v['grid']):v for v in readings if v['scope']==sc}
        def compare(label,x,y):
            if x not in by or y not in by:return
            a,b=by[x],by[y];delta=a['total_db']-b['total_db']
            ca=[v for v in error if v['id']==a['id'] and v['scope']==sc]
            cb=[v for v in error if v['id']==b['id'] and v['scope']==sc]
            for va,vb in list(product(ca,cb)) or [(None,None)]:
                row=dict(scope=sc,contrast=label,left=a['id'],right=b['id'],cuda_total_difference_db=delta,
                    cuda_excess_difference_db=a['excess_db']-b['excess_db'],propagation_difference_db=a['propagation_db']-b['propagation_db'],
                    both_output_screens=a['readout_screen'] and b['readout_screen'])
                if va and vb:
                    gap=va['model_minus_native_db']-vb['model_minus_native_db']
                    row.update(native_left=va['native_release'],native_right=vb['native_release'],
                          matching_version=va['native_release']==vb['native_release'],native_total_difference_db=delta-gap,
                          error_db=gap,within_005=abs(gap)<=EPS,ruler_contribution_db=va['ruler_contribution_db']-vb['ruler_contribution_db'])
                contrasts.append(row)
        for t in 'MF':
            for x,y in [('O2','O0'),('O1','O0'),('O2','O1')]:compare(f'610 {x}-{y} {t}',(x,'610',t),(y,'610',t))
        compare('897 Z2177-Z2188 F',('Z2177','897','F'),('Z2188','897','F'))
        for x,y in [('U','M'),('U','F'),('F','M')]:compare(f'118 {x}-{y}',('Z1778','118',x),('Z1778','118',y))
    for f,z in [('readings',readings),('timing',runtimes),('slopes',slopes),('sections',sections),('phase_comparison',phase),
                ('native_comparison',error),('contrasts',contrasts)]:
        if z:table(J/(f+'.csv'),z)
    table(B/'cuda_routes.science.csv',sci);save(source,stamp)
if __name__=='__main__':
    from reduce import done
    update(native(),done())
