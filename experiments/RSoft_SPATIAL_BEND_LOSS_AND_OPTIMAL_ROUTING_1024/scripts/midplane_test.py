"""Test the predicted Y-odd sign with native midpoint monitor phases.
A counterfactual sum with the same magnitudes tests whether the sign matters.
No free fit parameters. The complement is an ideal symmetric-propagator
diagnostic, not a bound on total physical uncertainty of the native run.
"""
from postbeam import *
import sys
D=ME/'vertical/extrema'
TIERS=['M','F','U']
LABELS=['z_um','fund','window','oddX','oddY','phase0','phasex','phasey']
def collect(all_required):
    # The basis functions must be real for a plain transpose, with the
    # correct parity under the y reflection (normal to the two arcs).
    for b,sign in zip(BFILES,[1,1,-1]):
        x,y,f,z=read_field(BASIS/b)
        assert np.max(abs(y+y[::-1]))<1e-12
        assert np.max(abs(f.imag))<1.e-12 and np.max(abs(f-f[::-1]*sign))<1.e-12
    obs=[]
    for s in cread(D/'selection.csv'):
        n=s['id'];l=int(s['half_arc_um'])
        for t in TIERS:
            ref=list((S/'beam_mode'/n/t).glob('*/success.json'))
            if not all_required and not ref:continue
            assert len(ref)==1
            a,d,m=valid_success(ref[0]);f=read_monitor(d);settings=a['settings']
            assert settings['length_um']==200+2*l and settings.get('lead',100)==100
            assert np.allclose(a['sequence'],[[l,0.,1/15000],[l,0.,-1/15000]],atol=1.e-12,rtol=0.)
            assert f[0,0]==0 and f[-1,0]==2*(l+100) and len(f)%2==1 and f[len(f)//2,0]==l+100
            for role,i in [('in',0),('mid',len(f)//2),('out',len(f)-1)]:
                obs.append(dict(id=n,tier=t,role=role,line=i+6,half_arc_um=l,height_um=s['height_um'],
                    feature=s['feature'],monitor_sha256=m['outputs']['out.mon'],**dict(zip(LABELS,f[i]))))
    if all_required:
        assert len(obs)==135
        cwrite(D/'midpoint_samples.csv',obs)
    return obs
def evaluate(rows):
    def key(r):return r['id'],r['tier']
    q={(key(r),r['role']):np.array([float(r[k]) for k in LABELS]) for r in rows}
    assert len(q)==len(rows)
    metrics=[]
    for r in rows:
        if r['role']!='mid':continue
        a,m,b=[q[key(r),k] for k in ['in','mid','out']]
        assert a[1]>.9999 and a[2]>.9999 and 2*m[0]==b[0]
        z=m[[1,3,4]]*np.exp(2j*np.deg2rad(m[5:8]))
        A=np.sqrt(b[1])
        # Complex amplitude is bilinear in the same input and reciprocal
        # field. Monitors are normalized to launched power; P0(in) = 1.
        assert abs(a[1]-1)<1e-6
        P=abs(z[0]+z[1]-z[2])
        C=abs(z[0]+z[1]+z[2])
        D=abs(z[0]+z[1])
        E=np.sqrt(abs(z[0]+z[1])**2+abs(z[2])**2)
        unk=m[2]-sum(abs(z))
        def dev(k):return -20*math.log10(k/A)
        metrics.append(dict(id=r['id'],tier=r['tier'],feature=r['feature'],half_arc_um=int(r['half_arc_um']),
             height_um=float(r['height_um']),observed_amp=A,Y_mid=m[4],X_mid=m[3],
             Y_relative_sq_deg=np.angle(-z[2]*np.conj(z[0]+z[1]),deg=True),residual_P=unk,
             reflected_amp=P,abs_err_amp=abs(P-A),residual_excess=abs(P-A)-unk,
             no_reflection_amp=C,no_reflection_err_amp=abs(C-A),dephased_amp=E,
             reflected_error_db=dev(P),omit_Y_error_db=dev(D),dephase_error_db=dev(E),
             no_reflection_error_db=dev(C),monitor_sha256=r['monitor_sha256']))
    return metrics
def summarize(metrics):
    sums=[]
    for tier in TIERS:
        for group in ['maximum','minimum','both']:
            k=[r for r in metrics if r['tier']==tier and (group=='both' or r['feature']==group)]
            if not k:continue
            x=lambda f:np.array([float(r[f]) for r in k])
            m=dict(tier=tier,group=group,n=len(k),median_mid_oddY=np.median(x('Y_mid')),
                   max_mid_oddX=max(x('X_mid')),max_abs_err=max(x('abs_err_amp')),
                   positive_ideal_excess=sum(x('residual_excess')>0),max_excess=max(x('residual_excess')),
                   no_reflection_exceeds=sum(x('no_reflection_err_amp')>x('residual_P')))
            for name in ['reflected','omit_Y','dephase','no_reflection']:
                err=abs(x(name+'_error_db'))
                m.update({name+'_mae_db':np.mean(err),name+'_max_db':max(err)})
            sums.append(m)
            if group=='both':print(tier,len(k),np.round([m[f] for f in ['reflected_mae_db','dephase_mae_db','no_reflection_mae_db','max_excess']],7),
                                  m['positive_ideal_excess'],m['no_reflection_exceeds'])
    return sums
def main():
    save=('--collect' in sys.argv or '--replay' in sys.argv)
    if '--replay' in sys.argv:r=cread(D/'midpoint_samples.csv')
    else:r=collect(save)
    metrics=evaluate(r)
    sums=summarize(metrics)
    if save:
        assert len(metrics)==45 and len(sums)==9
        cwrite(D/'midpoint_test.csv',metrics)
        cwrite(D/'midpoint_summary.csv',sums)
    if '--verify' in sys.argv:
        pair={(v['id'],v['tier']):v for v in cread(NR/'beam_pairs.csv')}
        for k in metrics:
            v=pair[k['id'],k['tier']]
            assert k['monitor_sha256']==v['monitor_sha256']
            assert abs(k['observed_amp']**2-float(v['end_fund']))<1.e-7
if __name__=='__main__':main()
