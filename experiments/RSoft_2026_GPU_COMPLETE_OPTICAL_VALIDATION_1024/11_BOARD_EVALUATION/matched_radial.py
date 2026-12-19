"""Separate kernel change from quadrature change using two matched 0.4 um control runs."""
from board_base import *
from radial_refinement import stats,TAGS
from itertools import combinations
import numpy as np
FRAC=(0.,.001,.0035,.01,.1,1.)
METHODS=('green_05','green_04','sem_04','sem_10')
def basepaths(tag):
    return [JOB/f'matrix_{tag}/{tag}_directed.npz',JOB/('green_fin_O2'if tag=='O2'else f'pressure_{tag}')/'scenario.npz',
            JOB/f'sem_fin_{tag}/stress.npz',JOB/f'sem_press_{tag}/stress.npz']
def publish(tag):
    deps=list(dict.fromkeys('board_'+p.parent.name for b in TAGS for p in basepaths(b)))
    return feed(tag,[(tag,'matched_radial.py',[],['checks.json','kernels.csv','independent_steps.csv','board_differences.csv',
        'departures.csv','per_receiver.csv','catalog_items.json','sources.csv'],dict(priority=13.22,lane='num',group='board_green',limit=1,ram=620,
        deps=deps+['board_near_all_complete','board_sem_press_compare']))])
def read(file,index):
    task=jread(file.parent/'task.json');assert task['state']=='COMPLETED' and task['outputs'][file.name]==sha(file)
    with np.load(file,allow_pickle=False)as z:
        if index==0:
            A=lambda k:z['stress_'+k+'_power'];mask=z['stress_mask']
        else:
            A=lambda k:z[k];mask=z['scenario_mask']if index==1 else z['stress_mask']
            assert float(z['step_um'])==(.4 if index in (1,2)else 1.)
        values=np.stack([np.stack([A(k+'_'+side)for side in ('lower','upper')])for k in ('fund','odd')])
    assert mask.sum()==1047552 and np.all(mask==~np.eye(1024,dtype=bool))
    assert np.array_equal(np.all(np.isfinite(values),axis=(0,1)),mask)
    assert min(np.min(v[:,mask])for v in values)>0.
    assert np.nanmax(values[:,0]/values[:,1])<=1.+1.e-10
    return values,mask
def main():
    files=[Path(__file__),HERE/'radial_refinement.py',HERE/'sem_pressure.py',HERE/'pressure.py',HERE/'board_base.py',
        JOB/'sem_press_compare/SEM_PRESSURE.csv']
    summary=[];transforms=[];contrast=[];steps=[];receivers=[];items=[]
    table={(r['board']):r for r in cread(files[-1])}
    values={}
    for tag in TAGS:
        paths=basepaths(tag);files.extend(paths)
        data={}
        for c,d in enumerate(paths):
            files.extend([d.parent/'task.json',d.parent/'sources.csv'])
            name=METHODS[c];data[name],valid=read(d,c)
        for name,old,new in [('green','green_05','green_04'),('sem','sem_10','sem_04')]:
            for q,mode in enumerate(('fund','odd')):
                A=data[old][q];B=data[new][q]
                dis=(np.maximum(A[0],B[0])>np.minimum(A[1],B[1])*(1.+1.e-10))
                ra,rb=np.nansum(A,axis=1),np.nansum(B,axis=1)
                err=np.maximum(ra[0],rb[0])>np.minimum(ra[1],rb[1])*(1.+1.e-10)
                steps.append(dict(board=tag,model=name,mode=mode,first=old,refinement=new,
                    directed=int(valid.sum()),pair_intervals_disjoint=int(dis.sum()),receiver_intervals_disjoint=int(err.sum()),
                    rx_peak_delta_db=db(rb[1].max()/ra[1].max()),physical_confidence=False))
                assert not dis.any()and not err.any()
        for f in FRAC:
            results={};by_rx={};pair_matrices={}
            for name,Q in data.items():
                pair=(1.-f)*Q[0]+f*Q[1];pair_matrices[name]=pair
                by_rx[name]=np.nansum(pair,axis=1)
                for idx,side in enumerate(['lo','hi']):
                    key=(tag,f,name,side);r=stats(pair[idx])
                    r['aligned_scalar_peak_db']=db(max(np.nansum(np.sqrt(pair[idx]),axis=0))**2)
                    summary.append(dict(board=tag,odd_fraction=f,kernel_and_step=name,limit=side,**r,
                        numerical_band_only=True,absolute_valid=False))
                    results[name,side]=r;values[key]=r
            if f==.01:
                for tag1,scope in [('green_05','green'),('sem_10','sem')]:
                    assert abs(results[tag1,'hi']['rx_peak_db']-float(table[tag][scope+'_inbound_max_db']))<1.e-7
                for k in range(1024):
                    r=dict(board=tag,receiver=k+1)
                    for name in METHODS:
                        r[name+'_db']=db(by_rx[name][1,k])
                        r[name+'_primary']=int(np.nanargmax(pair_matrices[name][1,:,k])+1)
                    r['matched_difference_db']=r['sem_04_db']-r['green_04_db'];r['absolute_valid']=False
                    receivers.append(r)
            for metric in ('pair_peak_db','rx_peak_db','rx_mean_db','rx_p95_db','rx_p99_db','aligned_scalar_peak_db'):
                v0,v1,v2,v3=[results[c,'hi'][metric]for c in METHODS]
                base=dict(board=tag,metric=metric,odd_fraction=f,green_05_db=v0,green_04_db=v1,sem_04_db=v2,sem_10_db=v3,
                    original_sem10_minus_green05_db=v3-v0,green04_minus_green05_db=v1-v0,matched_sem04_minus_green04_db=v2-v1,
                    sem10_minus_sem04_db=v3-v2,discretization_contribution_db=(v1-v0)+(v3-v2),
                    matched_delta_low_db=results['sem_04','lo'][metric]-v1,matched_delta_high_db=v2-results['green_04','lo'][metric],
                    peak_source_same=results['sem_04','hi']['peak_source']==results['green_04','hi']['peak_source'],
                    peak_target_same=results['sem_04','hi']['peak_receiver']==results['green_04','hi']['peak_receiver'],
                    peak_rx_same=results['sem_04','hi']['max_sum_receiver']==results['green_04','hi']['max_sum_receiver'],absolute_valid=False)
                assert abs((v3-v0)-(v2-v1)-base['discretization_contribution_db'])<1.e-10
                transforms.append(base)
            del by_rx,pair_matrices
        print(tag,len(summary),flush=True)
        del data
    for a,b in combinations(TAGS,2):
        for f in FRAC:
            for metric in ('pair_peak_db','rx_peak_db','rx_mean_db','rx_p95_db','rx_p99_db','aligned_scalar_peak_db'):
                r=dict(first=a,second=b,metric=metric,odd_fraction=f)
                for k in METHODS:
                    p=values[a,f,k,'hi'][metric];q=values[b,f,k,'hi'][metric]
                    r[k+'_change_db']=q-p
                    r[k+'_lo_db']=values[b,f,k,'lo'][metric]-p
                    r[k+'_hi_db']=q-values[a,f,k,'lo'][metric]
                r['matched_kernel_shift_db']=r['sem_04_change_db']-r['green_04_change_db']
                r['matched_sign_same']=np.sign(r['sem_04_change_db'])==np.sign(r['green_04_change_db'])
                r['physical_ranking_valid']=False;contrast.append(r)
    for name,data in [('kernels',summary),('independent_steps',steps),('board_differences',contrast),('departures',transforms),('per_receiver',receivers)]:
        cwrite(name+'.csv',data)
        items.append(dict(board='Z1778,O2,Z2177',section='stress',kind='matched_radial_'+name,name=name+'.csv',units='dB, fraction, count',
           scope='3 boards. Both kernels 0.4 um matched controls, compared with 0.5 um Green and 1.0 um SEM',
           tier='matched_quadrature_stress',status='PARTIALLY_VALIDATED',notes='No physical bound. Clamped 100 um far contributions in both.'))
    jwrite('catalog_items.json',items);cwrite('sources.csv',manifest(files))
    jwrite('checks.json',dict(boards=TAGS,individual_kernel_steps=len(steps),per_receiver=len(receivers),interval_nonoverlap=0,
       compared_pair_intervals=sum(r['directed']for r in steps),matched=True,absolute_valid=False,
       caveat='0.4 um is the same longitudinal panel selection. Kernel tables and their interpolation conventions remain model-specific.'))
if __name__=='__main__':main()
