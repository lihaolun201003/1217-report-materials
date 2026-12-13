"""Locked group splits for finite-domain proxies. No proxy fills missing records."""
from recipes import *
from sweep import SW
from postbeam import NR
from scipy.optimize import nnls
from scipy.spatial.distance import cdist
from sklearn.preprocessing import PolynomialFeatures,StandardScaler
from sklearn.linear_model import Ridge
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import Matern,WhiteKernel
from sklearn.pipeline import make_pipeline
from sklearn.metrics import r2_score
from collections import Counter,defaultdict
from functools import lru_cache
import argparse

MOD=ROOT/'07_loss_model_fitting'
# Geometry-only explanatory features. No test loss is used to select them.
XCOL=['length_mm','height_um','vertical_travel_um','theta_deg','spatial_deg','slope','curvature',
      'jump2','plane_change_deg','integral_k2','arc_count','line_count','odd_phasor2','skew','long','through']
PHYS=['integral_k2','jump2','odd_phasor2']
METHODS=['jump_nnls','inverse_distance','piecewise_ridge','quadratic_ridge','matern_gp','independent_M','independent_F','field_residual','paraxial_s28w','forward_h28w','straight_s16w','straight_s24w']
@lru_cache(maxsize=1)
def beat_rate():
    modes=[float(r['effective_index']) for r in cread(RF/'optical_database/mode_properties.csv') if r['basis']=='weak_guidance_scalar' and r['baseline']=='True']
    assert len(modes)==3
    return (modes[0]-mean(modes[1:]))*2*math.pi/1.31

def features(seq,kind,stats):
    mat=np.asarray(seq,float);mm=mat[:,0]*.001; K=mat[:,1:]*1000.
    s=np.r_[0,np.cumsum(mat[:,0])]
    jump=np.diff(np.vstack([[0.,0.],K,[0.,0.]]),axis=0)
    jump2=np.sum(jump*jump)
    phasor=(jump*np.exp(1j*beat_rate()*s)[:,None]).sum(0)
    gram=K@K.T
    # Keep reflected and rotated copies in a single split, without sharing their solves.
    # Extra rounding is for conservative group membership only.
    group=uid([np.rint(1e5*mm).astype(int).tolist(),np.rint(1e9*gram).astype(int).tolist()])[:20]
    return dict(group=group,length_mm=sum(mm),height_um=abs(stats['dz_um']),vertical_travel_um=stats['travel_um'],
          theta_deg=stats['theta_xy_abs_deg'],spatial_deg=stats['angle_3d_deg'],slope=stats['max_abs_slope'],
          curvature=stats['curvature_max_mm_inv'],jump2=jump2,plane_change_deg=stats['max_plane_change_unoriented_deg'],
          integral_k2=np.dot(mm,np.sum(K*K,axis=1)),arc_count=stats['n_arcs'],line_count=stats['n_lines'],
          odd_phasor2=np.sum(abs(phasor)**2),skew=int(kind=='skew_turn'),long=int(kind=='long_ramp'),through=int(kind=='through_ramp'))
def rows():
    data=[]
    occ=cread(G/'occurrences.csv');primary={v['id'] for v in occ if v['board'] in ('Z1778','Z2177')}
    for source,path in [('real',G/'centerlines.json'),('initial',SW/'initial.json'),('adaptive',SW/'adaptive.json')]:
        if not path.exists():continue
        for name,r in jread(path).items():
            k=r['kind'] if source=='real' else {'E':'skew_turn','F':'through_ramp'}[r['family']]
            if k=='traditional':continue
            feat=features(r['sequence'],k,r['stats'])
            data.append(dict(id=name,kind=k,source=source,primary=name in primary,**feat))
    return data
def folds(data):
    pri=lambda v:v['source']=='real' and v['primary']
    regular=lambda v:v['source']!='adaptive'
    ops=[
         ('real_priority',lambda v:v['source']=='real',pri),
         ('angle_30_to_60',regular,lambda v:30-1e-6<=v['theta_deg']<=60+1.e-6),
         ('height_400_plus',regular,lambda v:v['height_um']>=400-1.e-6),
         ('radius_40_plus',regular,lambda v:v['curvature']<=1/40+1.e-6),
         ('adaptive_native',lambda v:True,lambda v:v['source']=='adaptive')]
    for name,in_scope,hold in ops:
        test=[i for i,v in enumerate(data) if in_scope(v) and hold(v)]
        if not test:continue
        test_groups={data[i]['group'] for i in test}
        rest={v['group'] for v in data if in_scope(v)}-test_groups
        groups=sorted(rest,key=lambda x:uid(['split_v1',name,x]))
        nc=min(len(groups)//3,max(10,round(.2*len(groups))))
        splits=[set(groups[nc:]),set(groups[:nc]),test_groups]
        train,cal=[[i for i,v in enumerate(data) if in_scope(v) and v['group'] in ss] for ss in splits[:2]]
        assert not set(train)&set(test) and len(train)>0 and len(cal)>0
        for a,b in ((train,test),(train,cal),(test,cal)):
            assert not {data[i]['group'] for i in a}&{data[i]['group'] for i in b}
        yield name,np.array(train),np.array(cal),np.array(test)
def freeze():
    data=rows()
    cwrite(MOD/'features.csv',data)
    jwrite(MOD/'splits.json',{f:{s:[data[i]['id'] for i in q] for s,q in zip(('training','calibration','holdout'),(t,c,e))} for f,t,c,e in folds(data)})
    print('feature groups',len(data),len({r['group'] for r in data}),[(k,len(t),len(c),len(e)) for k,t,c,e in folds(data)])
    return data

def guided_physics(data):
    # No measured spatial loss is used in these four estimators. Use the
    # same level for every case. The CN variants target the measured straight beat.
    import gzip
    lookup={}
    for z,name in [('s28w','paraxial_s28w'),('h28w','forward_h28w')]:
        with gzip.open(ROOT/'06_physical_mechanism/coherent'/(z+'_parts.csv.gz'),'rt',encoding='utf8') as f:
            table={r['id']:r for r in csv.DictReader(f)}
        table.update({r['id']:r for r in cread(SW/('coherent_'+z+'.csv'))})
        lookup[name]=table
    for z in ['s16w','s24w']:
        table=cread(MOD/'propagator'/(z+'_response.csv'))
        lookup['straight_'+z]={r['id']:r for r in table if r['tier']=='M'}
    for r in data:
        for name,table in lookup.items():
            v=table[r['id']]
            L=float(v['length_um'])*.001 if 'length_um' in v else float(v['length_mm'])
            assert abs(L-r['length_mm'])<1.e-8
            for scope in api.SCOPES:r[name+'_'+scope]=float(v[scope+'_db'])
    return lookup

def measure_native(data):
    src={(r['id'],r['tier']):r for r in cread(NR/'beam_pairs.csv')}
    field={(r['id'],r['tier']):r for r in cread(NR/'scalar_pairs.csv')}
    for v in data:
        name=v['id'];t={'real':'M','initial':'sweep','adaptive':'adaptive'}[v['source']]
        native=src[name,t]
        assert float(native['input_fund'])>.9999
        for scope in api.SCOPES:
            v[scope]=float(native[scope+'_db'])
            for tier in ['M','F']:
                z=field.get((name,tier))
                v[tier+'_'+scope]=float(z[scope+'_db']) if z else math.nan
        v['native_tier']=t
        v['native_monitor_sha256']=native['monitor_sha256']

def scores(a,b):
    d=b-a
    return dict(r2=r2_score(a,b) if len(a)>1 and np.ptp(a)>0 else None,rmse_db=np.sqrt(np.mean(d*d)),
       mae_db=np.mean(abs(d)),max_abs_db=max(abs(d)),q95_abs_db=np.quantile(abs(d),.95),
       residual_mean_db=mean(d),q05_db=np.quantile(d,.05),median_db=np.median(d),q95_db=np.quantile(d,.95))

def predictions(data,scope,training,cal,test):
    x=np.array([[r[c] for c in XCOL] for r in data])
    p=np.array([[r[c] for c in PHYS] for r in data]);y=np.array([r[scope] for r in data])
    kinds=np.array([r['kind'] for r in data])
    a=training;others=np.r_[cal,test]
    f=StandardScaler().fit(x[a])
    z=f.transform(x)
    coef=nnls(p[a],y[a])[0]
    yield 'jump_nnls',p[others]@coef,dict(zip(PHYS,coef))
    dist=cdist(z[others],z[a]);ix=np.argsort(dist,axis=1)[:,:6]
    w=1/(np.take_along_axis(dist,ix,axis=1)**2+1e-10)
    yield 'inverse_distance',np.sum(y[a][ix]*w,axis=1)/w.sum(1),dict(k=6,power=2)
    reg=Ridge(alpha=3.).fit(z[a],y[a])
    values=reg.predict(z[others])
    for kind in sorted(set(kinds)):
        g=a[kinds[a]==kind];m=kinds[others]==kind
        if len(g)>=12 and m.any():values[m]=Ridge(alpha=3.).fit(z[g],y[g]).predict(z[others[m]])
    yield 'piecewise_ridge',values,dict(alpha=3.,fallback='global if n<12')
    poly=make_pipeline(PolynomialFeatures(2,include_bias=False),StandardScaler(),Ridge(alpha=12.))
    yield 'quadratic_ridge',poly.fit(z[a],y[a]).predict(z[others]),dict(alpha=12.)
    gp=GaussianProcessRegressor(kernel=Matern(length_scale=3.,nu=1.5)+WhiteKernel(noise_level=.16),
                  normalize_y=True,optimizer=None,random_state=107)
    yield 'matern_gp',gp.fit(z[a],y[a]).predict(z[others]),dict(nu=1.5,scale=3.,noise=.16)
    for t in ['M','F']:
        m=np.array([r[t+'_'+scope] for r in data])
        if np.isfinite(m[others]).all():yield 'independent_'+t,m[others],dict(grid=t)
    m=np.array([r['M_'+scope] for r in data])
    if np.isfinite(m[np.r_[a,others]]).all():
        corr=Ridge(alpha=20.).fit(z[a],y[a]-m[a])
        yield 'field_residual',m[others]+corr.predict(z[others]),dict(alpha=20.)
    for label in METHODS[8:]:
        m=np.array([r[label+'_'+scope] for r in data])
        assert np.isfinite(m).all()
        yield label,m[others],dict(level=label.split('_')[1],calibration='straight M only' if label.startswith('straight') else 'none')

def run(real_only=False):
    data=rows()
    if real_only:data=[r for r in data if r['source']=='real']
    measure_native(data);guided_physics(data)
    known=jread(MOD/'splits.json')
    if real_only:known={'real_priority':known['real_priority']}
    sol=[];results=[];coeff={}
    for group,a,b,test in folds(data):
        if group not in known:continue
        for k,v in zip(['training','calibration','holdout'],[a,b,test]):
            assert [data[i]['id'] for i in v]==known[group][k]
        x=np.array([[r[c] for c in XCOL] for r in data])
        cats=np.array([r['kind'] for r in data])
        outside=((x[test]<x[a].min(0)-1.e-6)|(x[test]>x[a].max(0)+1.e-6)).any(1)|~np.isin(cats[test],cats[a])
        for sc in api.SCOPES:
            y=np.array([r[sc] for r in data])
            for method,pred,params in predictions(data,sc,a,b,test):
                yhat=pred[len(b):];truth=y[test];err=abs(pred[:len(b)]-y[b])
                # Calibration residual maxima by invariant geometry group.
                g=defaultdict(list)
                for i,e in zip(b,err):g[data[i]['group']].append(e)
                upper=sorted(max(v) for v in g.values())
                radius=upper[min(len(upper),math.ceil(.9*(len(upper)+1)))-1]
                r0=dict(split=group,scope=sc,method=method)
                results.append(dict(**r0,n_train=len(a),n_cal=len(b),n_test=len(test),n_outside=int(outside.sum()),
                     **scores(truth,yhat),cal_groups=len(g),radius90_db=radius,empirical_interval_fraction=mean(abs(yhat-truth)<=radius),
                     negative_predictions=int(np.sum(yhat<0.))))
                coeff[group+'__'+sc+'__'+method]=params
                for i,actual,v,exc in zip(test,truth,yhat,outside):
                    r=data[i]
                    sol.append(dict(**r0,id=r['id'],source=r['source'],kind=r['kind'],outside_feature_box=bool(exc),
                           true_db=actual,estimate_db=v,residual_db=v-actual,lower_db=v-radius,upper_db=v+radius,
                           monitor_sha256=r['native_monitor_sha256']))
    assert len(results)==len(known)*len(api.SCOPES)*len(METHODS)
    assert all({q['method'] for q in results if q['scope']==s and q['split']==g}==set(METHODS)
                     for s in api.SCOPES for g in known)
    base=MOD/'real_priority' if real_only else MOD
    cwrite((base if real_only else ROOT)/'model_validation.csv',results)
    cwrite(base/'held_out_predictions.csv',sol)
    jwrite(base/'model_parameters.json',dict(beat_rate_rad_um=beat_rate(),features=XCOL,models=coeff))
    if not real_only and (MOD/'real_priority/model_validation.csv').exists():
        for name in ['model_validation.csv','held_out_predictions.csv']:
            both=cread((ROOT if name.startswith('model') else MOD)/name)
            frozen=cread(MOD/'real_priority'/name)
            matched=[r for r in both if r['split']=='real_priority']
            assert len(matched)==len(frozen)
            for p,q in zip(matched,frozen):
                for col in p:
                    if p[col]!=q[col]:
                        assert math.isclose(float(p[col]),float(q[col]),abs_tol=5e-10),(name,col,p[col],q[col])
    for r in results:
        if r['scope']=='fund' and r['split']=='real_priority':
            print(r['method'],r['n_test'],round(r['r2'],5),round(r['rmse_db'],6),round(r['max_abs_db'],6))
if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    else:run('--real' in sys.argv)

