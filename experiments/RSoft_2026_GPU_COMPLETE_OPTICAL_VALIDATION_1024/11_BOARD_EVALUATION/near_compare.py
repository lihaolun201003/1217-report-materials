"""Validate scattered complex fields and summarize frozen local-mode scenarios, with missing terms retained."""
from board_base import *
from witness_joint import casepath
from collections import defaultdict,Counter
from history_loss import HIST
from reprice import stream,write_gz
import numpy as np
from numpy.linalg import norm
SCEN=('fixed_one_percent_near','frozen_odd_fraction','frozen_launch_power','frozen_launch_plus_tail')
def power(z):return np.sum(abs(z)**2,axis=-1)
def ph(f,i,j):
    if min(abs(f[i]),abs(f[j]))<1.e-8:return None
    return np.angle(f[i]*f[j].conjugate())
def replay(tag,dim,x,old,files):
    level=f'h{dim}w';src=tag if tag in ('G4','variable_radius','Z8204','Z1778','Z2177','Z2188')else 'LIB'
    source=HIST/f'{level}_{src}.csv.gz';files.append(source)
    ref={(int(r['id']),r['route_hash']):r for r in stream(source)}
    rows=[]
    for i,(sig,end)in enumerate(zip(x['route_signatures'],x['isolated_end_amplitudes']),1):
        r=ref[i,sig];cost=old[tag,i]
        assert sig==cost['v3_route_hash'] and r['seq_key']==cost['sequence']
        a=abs(end)**2;g=a.sum();odd=(a[1]+a[2])/g
        comp=np.array([float(r[k])for k in ('fund','end_x','end_y')])
        error=max(abs(a-comp));ds=-db(a[0]/float(r['ref_fund']))+.005*float(r['length_mm'])
        rows.append(dict(board=tag,level=level,route=i,route_signature=sig,sequence=cost['sequence'],
            fund=a[0],odd_X=a[1],odd_Y=a[2],guided=g,odd_fraction=odd,abs_power_error=error,
            odd_fraction_error=abs(odd-float(cost[level+'_odd_guided_fraction'])),
            isolated_loss_db=ds,isolated_loss_error_db=abs(ds-float(cost[level+'_isolated_db'])),absolute_native=False))
    assert len(rows)==1024
    return rows
def edge(x,k,tag,level):
    i=x['source'][k];j=x['receiver'][k];f=x['launch'][k];a=x['reverse_index0'][k]
    return dict(board=tag,level=level,source=i,receiver=j,source_route=x['route_signatures'][i-1],receiver_route=x['route_signatures'][j-1],
       station_index0=k,other_station_index0=a,source_station_um=x['station_um'][k],receiver_station_um=x['station_um'][a],
       category=x['class_names'][x['contact_class'][k]],gap_um=x['gap_um'][k],heading_deg=x['angle_deg'][k],
       exact_parallel_um=x['flat_overlap_um'][k],sense=x['sense'][k],stress_eligible=x['stress_mask'][k],acute=x['acute_mask'][k],
       pre_guided=x['launch_guided'][k],pre_fund=abs(f[0])**2,pre_odd_X=abs(f[1])**2,pre_odd_Y=abs(f[2])**2,
       pre_odd_fraction=x['frozen_fraction'][k],X_minus_fund_rad=ph(f,1,0),Y_minus_fund_rad=ph(f,2,0),X_minus_Y_rad=ph(f,1,2),
       post_fund_input_power=x['receiver_readout_power0'][k],post_best_odd_input_power=x['receiver_peak_odd_power'][k],
       **{key+'_db':db(x[key][k])for key in SCEN},nominal_transfer_valid=False)
def compare(tags,dims):
    legacy=JOB/'continuous/continuous_routes.csv.gz';old={(r['board'],int(r['route_id'])):r for r in stream(legacy)if r['scope']=='fund'}
    files=[Path(__file__),HERE/'witness_joint.py',HERE/'witness_states.py',HERE/'board_base.py',legacy]
    tests=[];summary=[];odd=[];priority=[];dominant=[];layers=[];endpoint=[];contrasts=[];drifts=[];plots=[];inventory=[]
    for tag in tags:
        print(tag,flush=True);seen={}
        for dim in dims:
            level=f'h{dim}w';d=casepath(tag,dim)
            paths=[d/n for n in ('complex_states.npz','stress.csv','odd_by_class.csv','checks.json','anchor_replay.csv','channels.csv')]
            files.extend(paths);checks=jread(paths[3])
            with np.load(paths[0])as z:x={n:z[n]for n in z.files}
            n=len(x['source']);assert checks['directed_stations']==n and x['level'].item()==level
            i=x['source'].astype(int)-1;j=x['receiver'].astype(int)-1;r=x['reverse_index0']
            assert np.all(i[r]==j)and np.all(j[r]==i) and np.all(r[r]==np.arange(n))
            valid=x['stress_mask'];f=x['launch'];q=x['own_tail'][r];frac=x['frozen_fraction']
            assert np.max(abs(power(f)-x['launch_guided']))<1.e-9 and np.min(power(f))>0.
            assert np.max(abs(power(f[:,1:])/power(f)-frac))<1.e-9
            assert np.max(abs(power(q[:,:,0])-x['receiver_readout_power0']))<1.e-9
            assert np.max(abs(norm(q[:,:,1:],2,axis=(1,2))**2-x['receiver_peak_odd_power']))<1.e-9
            archive=replay(tag,dim,x,old,files);endpoint.extend(archive)
            max_power=max(v['abs_power_error']for v in archive);max_odd=max(v['odd_fraction_error']for v in archive)
            print(level,'endpoint',max_power,max_odd,flush=True)
            assert max_power<1.e-7 and max_odd<1.e-7
            src=JOB/f'class_{tag}/classes.npz';files.append(src)
            with np.load(src)as z:
                rank=z['source_layer_rank'];A=rank[i,j];B=rank[j,i];m=z['nearest_witness_index']
                assert np.all(m[i,j]==x['anchor_index0'])and np.count_nonzero(m>=0)==n
            delta=abs(A.astype(int)-B.astype(int));zero=(A==0)|(B==0)
            tests.append(dict(board=tag,level=level,directed_samples=n,usable_samples=int(valid.sum()),sampled_receivers=np.unique(j[valid]).size,
                anchors=checks['anchor_events'],prefix_error=checks['input_error'],suffix_error=checks['suffix_error'],
                endpoint_closure=checks['end_closure_error'],archived_endpoint_power_error=max_power,
                archived_endpoint_odd_fraction_error=max_odd,source=paths[0].relative_to(NEW).as_posix(),source_sha=sha(paths[0])))
            summary.extend(cread(paths[1]));odd.extend(cread(paths[2]))
            for a,b in PRIORITY.get(tag,[])+([(329,185),(406,201)]if tag=='O2'else[]):
                k=np.flatnonzero((i==a-1)&(j==b-1)).item()
                priority.append(dict(**edge(x,k,tag,level),origin='initial_14'if(a,b)in PRIORITY[tag]else'new_sensitivity'))
            bands={'same':~zero&(delta==0),'adjacent':~zero&(delta==1),'other':~zero&(delta>=2),'transition':zero}
            assert np.all(np.sum(list(bands.values()),axis=0)==1)
            for name in SCEN:
                p=x[name]
                assert np.array_equal(valid,np.isfinite(p))and np.all(p[valid]>0.)
                candidates=np.flatnonzero(valid);order=candidates[np.argsort(-p[candidates])]
                for k,y in enumerate(order[:25],1):dominant.append(dict(rank=k,scenario=name,**edge(x,int(y),tag,level)))
                for label,near in bands.items():
                    m=near&valid;ii=np.flatnonzero(m)
                    if not len(ii):continue
                    pk=ii[np.argmax(p[m])];s=np.bincount(j[m],weights=p[m],minlength=1024);has=s>0
                    layers.append(dict(board=tag,level=level,scenario=name,group=label,pairs=len(ii),receivers=int(has.sum()),
                       source=i[pk]+1,receiver=j[pk]+1,peak_db=db(p[pk]),peak_receiver=int(np.argmax(s)+1),
                       rx_peak_db=db(max(s)),rx_mean_covered_db=db(s[has].mean()),share_of_linear_sum=p[m].sum()/p[valid].sum(),
                       reference='one nearest witness per pair, not a physical decomposition'))
                if dim==28:seen[name]=(p.copy(),i.copy(),j.copy())
                elif 28 in dims:
                    u,pi,pj=seen[name];assert np.array_equal(pi,i)and np.array_equal(pj,j)
                    change=10.*np.log10(u[valid]/p[valid]);W=np.bincount(j[valid],weights=u[valid],minlength=1024)
                    Z=np.bincount(j[valid],weights=p[valid],minlength=1024);mask=(W>0)&(Z>0);drift=10.*np.log10(W[mask]/Z[mask])
                    drifts.append(dict(board=tag,scenario=name,count=len(change),h28_minus_h24_peak_db=db(max(W)/max(Z)),
                       h28_peak_receiver=int(np.argmax(W)+1),h24_peak_receiver=int(np.argmax(Z)+1),
                       pair_change_gt_1db=int((abs(change)>1.).sum()),pair_p95_abs_db=np.quantile(abs(change),.95),pair_max_abs_db=max(abs(change)),
                       rx_change_gt_1db=int((abs(drift)>1.).sum()),rx_p95_abs_db=np.quantile(abs(drift),.95),
                       rx_max_abs_db=max(abs(drift)),absolute_valid=False))
            if dim==28:
                data=dict(route_ids=np.arange(1,1025))
                for key in ('station_um','gap_um','angle_deg','frozen_fraction','launch_guided','receiver_peak_odd_power',*SCEN):
                    v=np.full((1024,1024),np.nan);v[i,j]=x[key];data[key]=v
                for key in ('stress_mask','acute_mask'):
                    v=np.zeros((1024,1024),bool);v[i,j]=x[key];data[key]=v
                data['sample_mask']=np.isfinite(data['station_um']);data['absolute_valid']=np.zeros((1024,1024),bool)
                filename=tag+'_witness.npz';np.savez_compressed(filename,**data)
                inventory.append(dict(section='stress',kind='witness_matrix',name=filename,board=tag,units='linear power, fraction, um, deg',
                    scope='selected geometric contacts',tier='frozen_angular_sensitivity',notes='No radiation transfer, unresolved physical endpoints. Apply stress_mask for power arrays.',status='PARTIALLY_VALIDATED'))
        del x,seen
    ref={(v['board'],v['level'],v['scenario'],v['scope']):v for v in summary}
    for t1,t2 in [('Z1778','O2'),('Z1778','Z2177'),('O2','O3'),('O2','O6'),('O2','R4')]:
        if not (t1 in tags and t2 in tags):continue
        for level in [f'h{n}w'for n in dims]:
            for name in SCEN:
                for zone in ('nearest_non_crossing','acute_tangent_only'):
                    a,b=[ref[t,level,name,zone]for t in (t1,t2)]
                    keys=('pair_peak_db','peak_rx_db','mean_rx_db','p95_rx_db','p99_rx_db')
                    contrasts.append(dict(first=t1,second=t2,level=level,scenario=name,scope=zone,
                       first_peak_rx=a['peak_receiver'],second_peak_rx=b['peak_receiver'],
                       **{'second_minus_first_'+key:float(b[key])-float(a[key])for key in keys},physical_rank=False))
    cwrite('checks_by_board.csv',tests);cwrite('frozen_scenarios.csv',summary);cwrite('board_differences.csv',contrasts)
    cwrite('odd_by_class.csv',odd);cwrite('priority_16.csv',priority);cwrite('strong_pairs.csv',dominant);cwrite('layer_contributions.csv',layers)
    write_gz(Path('end_replay.csv.gz'),endpoint)
    if drifts:cwrite('basis_sensitivity.csv',drifts)
    cwrite('sources.csv',manifest(files))
    for filename in ['checks_by_board.csv','frozen_scenarios.csv','board_differences.csv','odd_by_class.csv','priority_16.csv','strong_pairs.csv',
                      'layer_contributions.csv','end_replay.csv.gz']+(['basis_sensitivity.csv']if drifts else[]):
        inventory.append(dict(section='real_structure',kind='near_'+filename.split('.')[0],name=filename,board='all' if len(tags)==11 else 'subset',
              units='dB, linear power, um, fraction, rad',scope='isolated complex histories at nearest contact or straight midpoint',
              tier='frozen_site_sensitivity',notes='No unmeasured power fill. Uses isolated guide coefficients at a single point per pair.',status='PARTIALLY_VALIDATED'))
    jwrite('catalog_items.json',inventory)
    jwrite('checks.json',dict(boards=list(tags),levels=list(dims),all_directed_near_per_level=sum(v['directed_samples']for v in tests if v['level']=='h28w'),
         anchors_per_level=sum(v['anchors']for v in tests if v['level']=='h28w'),priority_records=len(priority),
         maximum_prior_power_error=max(x['archived_endpoint_power_error']for x in tests),maximum_prefix_error=max(x['prefix_error']for x in tests),
         maximum_suffix_error=max(x['suffix_error']for x in tests),physical_rank=False,absolute_valid=False,
         omitted='far pairs, crossings and unmodeled physics are not zeros. Acute screen excludes all angles of 90 degrees or more.'))
if __name__=='__main__':
    tags=['Z1778','O1','O2','O3','O6','R4']if sys.argv[1]=='pilot'else list(BOARDS)
    compare(tags,[28]if sys.argv[2]=='28'else [28,24])
