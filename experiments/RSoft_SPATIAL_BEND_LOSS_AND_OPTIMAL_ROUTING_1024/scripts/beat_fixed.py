"""Use the switch identified by the installed RSoft CAD, not kbar on its own.
The non-switched trial remains an adverse control. Runs are measurements of
the numerical solver, not optical nonlinearity of a passive glass guide.
"""
from beat_fraction import *
from functools import lru_cache
O=WORK/'fixed'
def deck(case):
    d,src=build({**case,'selector':FIXED})
    assert b'kbar = k0' in d and b'kbar_dynamic' not in d
    return b'kbar_dynamic = 0\n'+d,src
def configurations():
    for t,frac in [('M',[.01,.25,.1,.4]),('F',[.01,.25]),('U',[.01,.25])]:
        for q in frac:
            yield dict(tier=t,selector='fixed_manual',q=q,case=ident(t,'fixed',q),beat_prediction_um=prediction(t,0.))
def audit():
    groups=defaultdict(dict)
    for f in [WORK/'results.csv',O/'results.csv']:
        if not f.is_file():continue
        for r in cread(f):
            a=(r['tier'],r['axis'],float(r['q']))
            assert r['selector'] not in groups[a]
            groups[a][r['selector']]=r
    out=[];sums=[]
    for (tier,axis,q),g in sorted(groups.items()):
        a=g.get(DEFAULT);b=g.get(FIXED);c=g.get('fixed_manual')
        if not a:continue
        ref=float(a['measured_um'])
        def monitor(row):
            d=S/row['raw']
            assert row['monitor_sha256']==sha(d/'out.mon')
            return read_monitor(d)
        v=monitor(a)
        d=dict(tier=tier,axis=axis,odd_share=q,auto_um=ref,prediction_um=float(a['beat_prediction_um']),auto_error_um=float(a['residual_um']),
               auto_sha=a['monitor_sha256'])
        if b:
            u=monitor(b);assert u.shape==v.shape and np.array_equal(u[:,0],v[:,0])
            diff=np.deg2rad((u[:,6:8]-u[:,5,None])-(v[:,6:8]-v[:,5,None]))
            d.update(kbar_only_um=b['measured_um'],kbar_only_error_um=float(b['measured_um'])-ref,
                 bitwise_match=b['monitor_sha256']==a['monitor_sha256'],kbar_only_max_power_error=max(abs(u[:,1:5]-v[:,1:5]).ravel()),
                 kbar_only_max_diff_phase_rad=max(abs(np.angle(np.exp(1j*diff))).ravel()),kbar_only_sha=b['monitor_sha256'])
        if c:
            r=monitor(c)
            assert not np.array_equal(v,r)
            d.update(fixed_manual_um=c['measured_um'],fixed_error_um=c['residual_um'],fixed_sha=c['monitor_sha256'])
        out.append(d)
    for t in ['M','F','U']:
        for name in ['auto_um','kbar_only_um','fixed_manual_um']:
            g=[r for r in out if r['tier']==t and name in r]
            if not g:continue
            x=np.array([r['odd_share'] for r in g]);y=np.array([float(r[name]) for r in g])
            if np.ptp(x)<.05:continue
            slope,b=np.polyfit(x,y,1)
            v=x if name!='fixed_manual_um' else np.zeros_like(x)
            exp=prediction(t,v)
            sums.append(dict(tier=t,quantity=name,runs=len(y)//2,slope_um=slope,intercept_um=b,
                       span_um=np.ptp(y),prediction_max_um=np.max(abs(y-exp)),max_line_residual_um=np.max(abs(y-b-x*slope))))
    if out:cwrite(O/'comparison.csv',out)
    if sums:cwrite(O/'sensitivity.csv',sums)
    return out,sums
def main(run,final):
    O.mkdir(exist_ok=True,parents=True)
    f=O/'CAD_saved_beta.ind'
    if not f.is_file():shutil.copyfile(S/'cad_test/refcheck.ind',f)
    assert 'kbar_dynamic = 0' in f.read_text()
    # All runs contain the same file-mode input as their raw counterparts.
    results=[]
    for c in configurations():
        n=c['case'];raw,src=deck(c);o=CONFIGS[c['tier']]
        (O/(n+'.ind')).write_bytes(raw)
        local=O/src.name
        if not local.exists():shutil.copyfile(src,local)
        assert sha(local)==sha(src)
        if run:
            d,m=execute_aux(n,raw,c,label='fixed_probe',args=[f'monitor_step_size={o["dz"]}'],auxiliary={src.name:src})
        else:
            files=[p for p in (S/'fixed_probe'/n).glob('*/attempt-*/execution.json') if jread(p)['success'] and jread(p)['design_sha256']==sha(raw)]
            if not files:continue
            d=files[-1].parent
        results+=evaluate(c,d)
        cwrite(O/'results.csv',results)
    out,trend=audit()
    for r in trend:print(r,flush=True)
    if final:
        assert len(results)==16 and len(out)==20 and len(trend)==8
        assert sum('fixed_manual_um' in r for r in out)==16 and sum('kbar_only_um' in r for r in out)==12
if __name__=='__main__':main('--run' in sys.argv,'--final' in sys.argv)
