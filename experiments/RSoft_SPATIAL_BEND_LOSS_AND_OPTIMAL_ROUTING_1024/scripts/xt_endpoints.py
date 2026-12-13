"""Re-read actual recorded terminal and blank traces. Never calls a device solver."""
from common import *
import gzip
X=ROOT/'10_crosstalk_validation'
M=X/'modal'
P=ROOT/'evidence/audit'
def dB(p):return 10*math.log10(p)
def proof(local=False):
    results=[];index=[];allrows=[]
    for k in ['port_1778','bent_neighbour']:
        d=M/k
        rows=cread(d/'continuous_checks.csv')
        assert len(rows)==(16 if k=='port_1778' else 8)
        graph=jread(d/'F/projection.json')
        f=d/'stations.csv.gz'
        if not local:
            with gzip.open(f,'rt') as src:compressed=list(csv.DictReader(src))
        else:traces=[]
        for v in rows:
            t=v['tier'];tag=v['board'];side=[int(v['source']),int(v['victim'])]
            assert side==[graph['source'],graph['victim']] and v['full_pair_valid']=='False'
            if local:
                a,b=[S/v[p+'_path'] for p in ['on','off']]
                for folder,prefix in zip([a,b],['on','off']):
                    assert sha(folder/'out.mon')==v[prefix+'_monitor_sha']
                    assert sha(folder/'out.fld')==v[prefix+'_field_sha']
                    assert sha(folder/'design.ind')==sha(d/t/('live.ind' if prefix=='on' else 'blank.ind'))
                # Capture all local rows used by the 25 um contrast rule in unscaled power.
                samples=[]
                for folder in [a,b]:
                    matrix=np.loadtxt(folder/'out.mon',skiprows=5)
                    assert matrix.shape[1]==11
                    s=float(v['z_um'])
                    if v['location']=='common':start=graph['peel_um']
                    elif v['location']=='output':start=s
                    else:start=dict(graph['extra_stations'])[v['location']]
                    q=matrix[(matrix[:,0]>=start-25.)&(matrix[:,0]<=s)]
                    assert q[-1,0]==s and len(q)>=24
                    samples.append((q[:,0],q[:,8:11].sum(axis=1)/matrix[0,1]))
                assert np.array_equal(samples[0][0],samples[1][0])
                z,a,b=samples[0][0],samples[0][1],samples[1][1]
                for s,x,y in zip(z,a,b):traces.append([t,v['location'],s,x,y])
            else:
                region=[r for r in compressed if r['tier']==t and r['station']==v['location']]
                z,a,b=[np.array([float(r[col]) for r in region]) for col in ['z_um','active','blank']]
            assert z[-1]==float(v['z_um']) and np.all(np.diff(z)>0) and np.isfinite([a,b]).all()
            floor=max(max(b),max(a)-min(a))
            snr=dB(a[-1]/floor)
            assert abs(dB(a[-1])-float(v['active_db']))<1.e-8 and abs(dB(b[-1])-float(v['blank_db']))<1.e-8
            assert abs(snr-float(v['margin_db']))<1.e-8 and (snr>10)==(v['local_contrast_pass']=='True')
            if v['location']=='output':
                with np.load(d/t/'monitor.npz',allow_pickle=False) as share:
                    for u,y in [('active',a),('blank',b)]:
                        q=share[u]
                        assert abs(q[-1,8:11].sum()/q[0,1]/y[-1]-1)<1.e-10
                source=np.load(X/(tag+'_crosstalk.npz'),allow_pickle=False)
                ix=tuple(j-1 for j in side)
                assert not source['native_valid'][ix] and np.isnan(source['native_power'][ix])
            allrows.append(dict(board=tag,tier=t,location=v['location'],source=side[0],receiver=side[1],z_um=z[-1],
                 active_db=dB(a[-1]),blank_db=dB(b[-1]),floor_db=dB(floor),contrast_db=snr,local_pass=snr>10,
                 n=len(z),full_pair_valid=False))
        if local:
            from ledger import compressed as put
            put(f,['tier','station','z_um','active','blank'],traces)
        group=[r for r in allrows if r['board']==tag and r['location']=='output']
        results.append(dict(board=tag,source=side[0],receiver=side[1],n_grids=len(group),
           minimum_local_margin_db=min(r['contrast_db'] for r in group),max_change_db=np.ptp([r['active_db'] for r in group]),
           partial_domain=True,full_pair_valid=False,table_sha256=sha(d/'continuous_checks.csv'),excerpt_sha256=sha(f)))
    cwrite(M/'local_margins.csv',allrows)
    jwrite(P/'port_contrast.json',dict(cases=results,stations=len(allrows),complete_native_pairs=0))
    print(results,flush=True)
if __name__=='__main__':proof('--extract' in sys.argv)
