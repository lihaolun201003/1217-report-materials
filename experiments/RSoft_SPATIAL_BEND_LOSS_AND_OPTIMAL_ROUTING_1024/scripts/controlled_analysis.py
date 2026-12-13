"""Matched controlled contrasts, stratified by radius, angle, height and family.

Compare only computations on *both* sides of a pair. Symmetry checks are
comparisons of independent solves, never a source of substituted labels.
The hull is inter-model spread over an explicit panel, not a confidence limit.
"""
from common import *
from sweep import SW,devices
from postbeam import NR
from collections import Counter,defaultdict
import argparse

SCOPES=('fund','guided')
FAMILIES=('E','F','D','Dhalf')
MODELS=('BP_M','BP_F','FFT_M','FFT_F','s28w','h28w')
PAIRS=(('F','E'),('E','D'),('F','D'),('Dhalf','D'),('E','Dhalf'),('F','Dhalf'))
def observations(require):
    data=devices();aux=jread(SW/'controlled_D.json')
    geom={**data,**aux}
    initial=jread(SW/'initial.json')
    rows={}
    def add(key,m,r,ref,source,tier):
        assert (key,m) not in rows
        g=geom[key];p=g['pair']
        e=data['s'+p+'E'];f=data['s'+p+'F']
        if 'input_fund' in r:assert float(r['input_fund'])>.9999
        L=g['stats']['length_mm']
        if 'length_mm' in r:assert abs(L-float(r['length_mm']))<1.e-8
        if 'length_um' in r:assert abs(L*1000-float(r['length_um']))<.001
        canonical=e['pair']==uid([e['theta'],e['height'],e['R'],{}])[:12]
        z=dict(id=key,pair=p,family=key[13:],dataset='initial' if 's'+p+'E' in initial else 'adaptive',
             canonical=canonical,theta_deg=e['theta'],height_um=e['height'],R_mm=e['R'],
             F_leg_mm=f['run_mm'],F_ratio=f['peak_to_through_angle_ratio'],slope_max=g['stats']['max_abs_slope'],
             n_arcs=g['stats']['n_arcs'],length_mm=L,propagation_db=L*.005,model=m,
             fund_db=float(r['fund_db']),guided_db=float(r['guided_db']),source=source,tier=tier,result_sha256=ref)
        assert z['family'] in FAMILIES and z['family']==g.get('placement',g.get('family')) and ref
        assert all(math.dist(g['stats'][k],e['stats'][k])<1e-8 for k in ('start_mm','end_mm','t_in','t_out'))
        rows[key,m]=z
    for q in cread(NR/'beam_pairs.csv'):
        k=q['id'];t=q['tier']
        if k not in geom:continue
        if k in aux and t in ('M','F'):label='BP_'+t
        elif k in data and t in ('sweep','adaptive','sweepF'):label='BP_F' if t=='sweepF' else 'BP_M'
        else:continue
        add(k,label,q,q['monitor_sha256'],'beam_pairs.csv',t)
    for q in cread(NR/'scalar_pairs.csv'):
        k=q['id'];t=q['tier']
        if k in data and t in ('M','F'):add(k,'FFT_'+t,q,q['result_sha256'],'scalar_pairs.csv',t)
    for m in ['s28w','h28w']:
        src=SW/('coherent_'+m+'.csv')
        if src.exists():
            for q in cread(src):add(q['id'],m,q,q['sample_sha'],src.name,m)
    counts=Counter((r['model'],r['family']) for r in rows.values())
    if require:
        expected={'BP_M':(93,93,29,4),'BP_F':(20,20,4,4),'FFT_M':(93,93,0,0),'FFT_F':(93,93,0,0),
             's28w':(93,93,29,29),'h28w':(93,93,29,29)}
        assert all(tuple(counts[k,v] for v in FAMILIES)==arr for k,arr in expected.items()),counts
    return rows
def contrasts(obs):
    out=[]
    for a,b in PAIRS:
        for p in sorted({r['pair'] for r in obs.values()}):
            for m in MODELS:
                x=obs.get(('s'+p+a,m));y=obs.get(('s'+p+b,m))
                if x is None or y is None:continue
                meta={k:x[k] for k in ['pair','dataset','canonical','theta_deg','height_um','R_mm','F_leg_mm','F_ratio','model']}
                for scope in SCOPES:
                    u=x[scope+'_db'];v=y[scope+'_db'];dp=x['propagation_db']-y['propagation_db']
                    out.append(dict(**meta,scope=scope,contrast=a+'-'+b,first_id=x['id'],second_id=y['id'],a_db=u,b_db=v,
                               delta_db=u-v,delta_mm=x['length_mm']-y['length_mm'],dprop_db=dp,delta_including_prop_db=u-v+dp))
    return out
def aggregate(diffs,require):
    groups=defaultdict(list);avail=defaultdict(dict)
    def cell(q):
        yield 'all'
        if not q['canonical']:
            yield 'slope_control';return
        yield 'canonical'
        if q['dataset']=='adaptive':yield 'adaptive'
        if q['height_um']<0:
            yield 'signed_check';return
        yield 'positive'
        if q['dataset']=='initial':yield 'initial_positive'
        if q['R_mm']==15:
            yield 'positive_R15'
            if q['dataset']=='initial':yield 'initial_positive_R15'
            yield 'R15_angle_'+('5_15' if q['theta_deg']<=15 else '30_45' if 30<=q['theta_deg']<=45 else '60_90' if q['theta_deg']>=60 else 'other')
            yield 'R15_height_'+('50_150' if q['height_um']<=150 else '200_300' if q['height_um']<=300 else '350_450')
        else:yield 'positive_Rgt15'
    for q in diffs:
        for g in cell(q):groups[q['model'],q['contrast'],q['scope'],g].append(q)
        avail[q['contrast'],q['pair'],q['scope']][q['model']]=q
    rows=[]
    for (m,c,s,k),q in groups.items():
        x=np.array([r['delta_db'] for r in q]);y=np.array([r['delta_including_prop_db'] for r in q])
        rows.append(dict(model=m,contrast=c,scope=s,selection=k,n=len(q),n_lower=int((x<0).sum()),n_below_minus005=int((x<-.005).sum()),
                n_within005=int((abs(x)<=.005).sum()),n_above005=int((x>.005).sum()),n_lower_with_prop=int((y<0).sum()),
                mean_first_db=mean([r['a_db'] for r in q]),mean_second_db=mean([r['b_db'] for r in q]),mean_delta_db=x.mean(),
                median_delta_db=np.median(x),min_delta_db=x.min(),max_delta_db=x.max(),mean_delta_with_prop_db=y.mean(),
                min_pair=q[x.argmin()]['pair'],max_pair=q[x.argmax()]['pair']))
    hull=[]
    for (c,p,s),v in avail.items():
        a=v.get('BP_M')
        if not a:continue
        f=[r['delta_db'] for r in v.values()];t=[r['delta_including_prop_db'] for r in v.values()]
        if require:assert len(f)>=3 and 'h28w' in v and 's28w' in v
        def status(data):
            return 'first_lower' if max(data)<-.005 else 'first_higher' if min(data)>.005 else 'undetermined'
        hull.append(dict(contrast=c,pair=p,scope=s,theta_deg=a['theta_deg'],height_um=a['height_um'],R_mm=a['R_mm'],
                        dataset=a['dataset'],canonical=a['canonical'],first_id=a['first_id'],second_id=a['second_id'],
                        n_models=len(v),low_db=min(f),high_db=max(f),range_db=np.ptp(f),decision=status(f),
                        low_with_prop_db=min(t),high_with_prop_db=max(t),decision_with_prop=status(t),
                        **{m+'_db':r['delta_db'] for m,r in v.items()}))
    return rows,hull
def mirror(obs):
    out=[]
    by={(r['model'],r['family'],r['theta_deg'],r['height_um'],r['R_mm']):r for r in obs.values() if r['canonical']}
    for (m,f,t,h,R),r in sorted(by.items()):
        if h>0:continue
        s=by.get((m,f,t,-h,R))
        if not s:continue
        out.append(dict(model=m,family=f,theta_deg=t,R_mm=R,abs_height_um=-h,up_id=s['id'],down_id=r['id'],
             down_minus_up_fund_db=r['fund_db']-s['fund_db'],down_minus_up_guided_db=r['guided_db']-s['guided_db'],
             down_minus_up_length_mm=r['length_mm']-s['length_mm']))
    return out
def main(require):
    obs=observations(require)
    diffs=contrasts(obs);rows,hull=aggregate(diffs,require)
    mirrors=mirror(obs)
    if require:
        assert len([x for x in mirrors if x['model']=='BP_M'])==24
        assert len(hull)==2*(93+29*2+4*3)
    print('observations',len(obs),'matched',len(diffs),'hulls',len(hull),'sign checks',len(mirrors))
    for q in rows:
        if q['selection']=='all' and q['scope']=='fund' and q['contrast'] in ['E-D','F-D','F-E','Dhalf-D']:
            print(q['model'],q['contrast'],q['n_lower'],'/',q['n'],round(q['mean_delta_db'],6),round(q['min_delta_db'],6),round(q['max_delta_db'],6))
    path=SW if require or '--freeze' in sys.argv else S/'partial'
    if '--freeze' in sys.argv:
        assert not require
        for name in ('FFT_M','FFT_F','s28w','h28w'):
            for group in ('E','F'):
                assert sum(r['model']==name and r['family']==group for r in obs.values())==93
    for fname,stats in [('observations',obs.values()),('contrasts',diffs),('summary',rows),('sign_hulls',hull),('signed',mirrors)]:
        if stats:cwrite(path/('controlled_'+fname+'.csv'),stats)
if __name__=='__main__':main(not {'--partial','--freeze'}.intersection(sys.argv))
