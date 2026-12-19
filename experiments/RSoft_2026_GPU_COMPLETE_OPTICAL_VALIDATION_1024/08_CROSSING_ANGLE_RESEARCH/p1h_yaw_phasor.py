"""Compare original P3 GL 4-port exports with 12-plane acquisitions and no-DFT controls.
Only already registered propagations are dependencies. This queue adds 8 CPU readouts.
"""
from p1h_yaw_measure import *
from angle_revision import active
from p1h_yaw_basis import independent
def records():
    current=active()
    _,_,fw=inputs()
    y0=[r for r in rows(Y/'roles_96.csv')if r['kind']=='zero']
    d=[]
    for r in y0:
        b=r['base'];role=r['role'];w=fw[b+'_phasors',role]
        q=current[w['task']][1];p=ROOT/q['cwd']/'design.ind'
        assert sha(p)==w['gl_design_sha']
        body=p.read_text()
        control=fw[b+'_baseline',role]
        z=current[control['task']][1];src=ROOT/z['cwd']/'design.ind'
        assert sha(src)==control['gl_design_sha']==r['existing_GL_sha256']
        # Test whether the four extra DFT requests are the only design change.
        def strip(t):return re.sub(r'(?ms)^time_monitor \d+\n(?:(?!^end time_monitor).)*?complexmonitor = 1.*?^end time_monitor\n','',t).strip()
        assert strip(body)==src.read_text().strip(),b
        monitors=[]
        for i,v in re.findall(r'(?ms)^time_monitor (\d+)\n(.*?)^end time_monitor\n',body):
            a=attrs(v)
            if a.get('complexmonitor')!='1':continue
            assert a['fieldoutputmask']=='127' and a['frequencyanalysis']=='TIMEMON_FA_DFT'
            monitors.append(dict(port='P'+str(len(monitors)+1),field=int(i),ordinal=1,distance_um=10.,
                   phi=float(a['phi']),xyz=[float(a['begin.'+k])for k in 'xyz']))
        assert len(monitors)==4
        d.append(dict(base=b,role=role,legacy_gl=w['task'],legacy_dir=q['cwd'],legacy_gl_sha=w['gl_design_sha'],
               zero_gl=r['id'],zero_dir=r['cwd'],zero_sha=r['declared_ind_sha256'],no_field_gl=z['id'],no_field_dir=z['cwd'],
               no_field_sha=control['gl_design_sha'],same_core_and_source=True,monitors=monitors))
    return d
def submit():
    d=records();jobs=[];output(Y/'phasor_references_16.csv',d)
    for i,b in enumerate(sorted(set(r['base']for r in d))):
        q=[r for r in d if r['base']==b]
        assert len(q)==2
        deps=[r[k] for r in q for k in ('legacy_gl','zero_gl','no_field_gl')]
        wd=Y/'phasors'/b;wd.mkdir(parents=True,exist_ok=True)
        once(wd/'plan.json',json.dumps(q,sort_keys=True,indent=2)+'\n')
        jobs.append(dict(id='p1h_yphase_'+b,lane='post',cmd=['python','-B','../../../../p1h_yaw_phasor.py','--measure'],
            cwd=wd.relative_to(ROOT).as_posix(),expects=['contrast.json','fields.csv','histories.csv'],priority=33.01+i*.0001,
            ram=510,threads=1,timeout=1200,group='p1h_yaw_read',limit=1,deps=deps))
    once(Y/'phasor_specs.jsonl',''.join(json.dumps(q,separators=(',',':'))+'\n'for q in jobs))
    print('contrast only',len(jobs))
    if '--register'in sys.argv:
        current=active()
        assert all(t in current for q in jobs for t in q['deps'])
        emit('p1h_yaw_phasor',jobs)
def phasor_folder(d,p,m):
    x,y,a,meta=pp.g.port(d,p['field'])
    if m['half']:
        pp.g.PARITY_Y=np.asarray([-1,1,-1,1,-1,1])*(1 if m['pol']==1 else-1)
        y,a,how=pp.g.signs(y,a)
    return x,y,a
def overlap(x,y):
    p=float(np.vdot(x,x).real);q=float(np.vdot(y,y).real)
    if min(p,q)<1.e-24:return dict(abs_correlation=None,residual_after_complex_fit=None,relative_scale=None)
    c=np.vdot(x,y)/p
    return dict(abs_correlation=float(abs(np.vdot(x,y))/math.sqrt(p*q)),relative_scale=float(abs(c)),
          fitted_phase_deg=float(np.angle(c,deg=True)),residual_after_complex_fit=float(np.linalg.norm(y-c*x)/math.sqrt(q)))
def compare(r):
    inputs={k:ROOT/r[k+'_dir']for k in ('legacy','zero','no_field')}
    tasks={k:verify_record(d,r[k+'_gl'])for k,d in inputs.items()}
    mon={k:np.loadtxt(d/'out.tmn',skiprows=3)for k,d in inputs.items()}
    old=mon['no_field'];series=[]
    assert old.shape[1]==61
    for k in ('legacy','zero'):
        same=mon[k].shape[0]==len(old)and np.array_equal(mon[k][:,0],old[:,0])
        vals=mon[k][:,:61]
        err=float(np.max(abs(old[:,1:]-vals[:,1:])))if same and vals.shape==old.shape else None
        series.append(dict(role=r['role'],base=r['base'],no_field_id=r['no_field_gl'],added_output=r[k+'_gl'],kind=k,
             common_axis=same,samples=len(mon[k]),all_60_equal=same and np.array_equal(vals,old),
             absolute_peak_sample_error=err,reference_sha=tasks['no_field']['outputs']['out.tmn'],probe_sha=tasks[k]['outputs']['out.tmn']))
    m=jread(inputs['zero']/'meta.json');new={p['port']:p for p in m['probes']if p['ordinal']==1}
    dt=pp.timestep(inputs['zero']);t0=pp.timestep(inputs['legacy']);obs=[]
    assert abs(dt-t0)<1e-10
    for p in r['monitors']:
        name=p['port'];right=new[name];flip=name=='P1'
        assert max(abs(x-y)for x,y in zip(p['xyz'],right['xyz']))<1.e-7
        assert abs((p['phi']+(180 if flip else 0))-right['phi'])<1.e-7
        witness=dict(base=r['base'],role=r['role'],port=name,original_id=r['legacy_gl'],expanded_id=r['zero_gl'],
               input_inward_sign=flip,xyz=p['xyz'],original_phi=p['phi'],expanded_phi=right['phi'],origin_mask=127,current_mask=126,
               current_periods=8,original_periods='solver default',clearance_um=right['clearance_um'])
        files=[f"out_m{p['field']}_f1_{c}.dat"for c in COMP]
        missing=[f for f in files if f not in tasks['legacy']['outputs']or not (inputs['legacy']/f).is_file()]
        if missing:
            obs.append(dict(**witness,missing=missing,status='UNRESOLVED'));continue
        for f in files:assert sha(inputs['legacy']/f)==tasks['legacy']['outputs'][f]
        a=pp.evaluate(inputs['legacy'],p,m,dt);b=pp.evaluate(inputs['zero'],right,m,dt)
        basis={lab+'_'+k:v for lab,subject in [('legacy',p),('zero',right)] for k,v in independent(inputs[lab],subject,m).items()}
        x,y,E=phasor_folder(inputs['legacy'],p,m);u,v,H=phasor_folder(inputs['zero'],right,m)
        if flip:u=-u[::-1];H=H[:,:,::-1]
        agree=x.shape==u.shape and y.shape==v.shape and np.allclose(x,u,rtol=0,atol=1e-6) and np.allclose(y,v,rtol=0,atol=1e-6)
        fit=overlap(E,H)if agree else {}
        p0=a['fwd'];p1=b['bwd']if flip else b['fwd']
        direct=a['fund'];mapped=b['bfund'] if flip else b['fund']
        sign=-1 if flip else 1
        diff=loss(mapped,direct);flux=loss(sign*b['net_dft'],a['net_dft'])
        valid=agree and right['clearance_um']>0 and fit.get('abs_correlation',0) is not None and p0>1e-10
        status='UNRESOLVED' if not valid or name in ('P3','P4')else 'PARTIALLY_VALIDATED'if close(diff,.005)and close(flux,.005) else 'UNCONVERGED'
        obs.append(dict(**witness,missing=[],field_set_sha=uid({f:tasks['legacy']['outputs'][f]for f in files}),
             grid_matches=agree,original_flux=a['net_dft'],expanded_flux_in_original_sign=sign*b['net_dft'],flux_loss_difference_db=flux,
             original_guided=p0,expanded_guided=p1,directed_guided_loss_difference_db=loss(p1,p0),original_fund=direct,expanded_fund=mapped,
             directed_fund_loss_difference_db=diff,original_gram_condition=a['fit_gram'],expanded_gram_condition=b['fit_gram'],
             original_yee_model_condition=a['observable_cond'],expanded_yee_model_condition=b['observable_cond'],**fit,**basis,status=status))
    return obs,series
def main():
    wd=Path.cwd();assert wd.is_relative_to(Y/'phasors')
    fields=[];samples=[]
    for r in jread(wd/'plan.json'):
        a,b=compare(r);fields+=a;samples+=b
    assert len(fields)==8 and len(samples)==4
    output(wd/'fields.csv',clear(fields));output(wd/'histories.csv',samples)
    summary=dict(utc=utc(),source=sha(Path(__file__)),basis=sha(A/'p1h_yaw_basis.py'),complete_DFT_ports=sum(not r['missing']for r in fields),
          matched_60_scalar_series=sum(r['all_60_equal']for r in samples),states=Counter(r['status']for r in fields),
          scope='Signed local coordinate transform and finite-aperture modal comparison only. Matched source and material. Different field masks and DFT time conventions remain visible.')
    save(wd/'contrast.json',summary);print(summary)
if __name__=='__main__':
    if '--measure'in sys.argv:main()
    else:submit()
