"""Prepare or evaluate the symmetry pilot. No physical computation in --prepare mode."""
from prepare_migration import P,R,V,sha,queue
import sys,json,os,time,math,statistics
from pathlib import Path
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[name]='1'
sys.path.insert(0,str(R/'17_AUTOMATION'))
from record import table,read,load,save
def prepare():
    q=P/'68_quarter.queue.jsonl'
    if q.exists():return
    chosen=[('width_minus','short'),('pitch_plus','long'),('contrast_plus','short'),('lambda_minus','short'),('lambda_plus','short')]
    jobs=[]
    pool=read(P/'numeric_observations.csv')
    for i,(scenario,size) in enumerate(chosen):
        group=[q for q in pool if q['scenario']==scenario and q['family'] in ('process_3d','check_3d')]
        item=(min if size=='short' else max)(group,key=lambda q:float(q['length_mm']))
        origin=R/item['evidence']
        x=next(q for q in load(origin.parent/'input.json')['items'] if q['key']==item['key'])
        assert sha(origin)==item['sha256'] and sha(origin.parent/'input.json')==load(origin.parent/'task.json')['inputs']['input.json']
        d=P/'quarter'/scenario;d.mkdir(exist_ok=True,parents=True)
        config=dict(scenario=scenario,archive=item,job=x,origin_input_sha=sha(origin.parent/'input.json'),
            quarter_sha=sha(P/'quarter_reference.py'),fft_sha=sha(V/'scripts/field.py'),order='ABBA' if i%2==0 else 'BAAB',
            cmp={'amplitude':1e-8,'phase_deg':1e-6,'power':1e-8,'loss_db':1e-8,'relative_field':1e-8})
        save(d/'input.json',config)
        jobs.append(dict(id='bfit_qdct_'+scenario,lane='num',cmd=['python','-B','../../quarter_test.py','--compare'],
           priority=18.51+i*.01,ram=178,threads=1,timeout=4200,deps=[item['id']],group='quarter_test',limit=1,
           cwd=d.relative_to(R).as_posix(),expects=['timings.csv','checked.json','short_fields.npz']))
    queue(q,jobs)
def compare():
    from quarter_reference import quarter,integrate,Config,np
    import scipy
    d=Path.cwd();plan=load(d/'input.json');item=plan['archive'];x=plan['job'];cfg=Config(**x['cfg'])
    assert d.is_relative_to(P/'quarter')
    assert plan['quarter_sha']==sha(P/'quarter_reference.py') and plan['fft_sha']==sha(V/'scripts/field.py')
    sample=R/item['evidence']
    assert sha(sample)==item['sha256'] and sha(sample.parent/'input.json')==plan['origin_input_sha']
    raw=load(sample)['raw'];old=raw['reference']
    seq=[[L,0.,0.] for L,kx,ky in x['seq']]
    # Actual breakpoints truncated independently to keep calibration short and noncommensurate.
    trial=[[min(t[0],780.008/(i+1)),0.,0.] for i,t in enumerate(seq[:6])]
    baseline,trace=integrate(trial,cfg,True)
    reduced,field=quarter(trial,cfg,True)
    field_err=float(np.linalg.norm(field-trace['field'])/np.linalg.norm(trace['field']))
    np.savez_compressed(d/'short_fields.npz',full=trace['field'],quarter_rebuilt=field,steps=np.array(trial))
    parts=[]
    for branch in plan['order']:
        t=time.perf_counter();start=time.process_time()
        r=integrate(trial,cfg,False)[0] if branch=='A' else quarter(trial,cfg)
        parts.append(dict(scenario=plan['scenario'],solver='full' if branch=='A' else 'quarter',tag=branch,
          wall_s=time.perf_counter()-t,cpu_s=time.process_time()-start,steps=r['steps'],length_um=r['length_um'],
          max_power_diff=max(abs(r[k]-baseline[k]) for k in ('fund','guided','window'))))
    table(d/'timings.csv',parts)
    ratio=lambda k:sum(v[k] for v in parts if v['tag']=='A')/sum(v[k] for v in parts if v['tag']=='B')
    t=time.perf_counter();start=time.process_time()
    new=quarter(seq,cfg)
    elapsed=time.perf_counter()-t;cpu=time.process_time()-start
    assert old['steps']==new['steps'] and abs(old['length_um']-new['length_um'])<1e-10
    mode=lambda r:complex(r['amps'][0],r['amps'][3])
    errs=dict(power=max(abs(old[k]-new[k]) for k in ('fund','guided','window','odd_x','odd_y')),
              amplitude=max(abs(u-v) for u,v in zip(old['amps'],new['amps'])),
              phase_deg=abs(float(np.angle(mode(new)*mode(old).conjugate(),deg=True))),
              loss_db=max(abs(-10*math.log10(raw['sample'][k]/new[k])-raw[k+'_db']) for k in ('fund','guided','window')),
              relative_field=field_err)
    passed=all(errs[k]<=v for k,v in plan['cmp'].items())
    result=dict(origin=item['id'],scenario=plan['scenario'],geometry=item['name'],op_order=plan['order'],validation=passed,
          width=cfg.core,wavelength=cfg.wave,index=cfg.ni,full=old,quarter=new,errors=errs,numpy=np.__version__,scipy=scipy.__version__,
          wall_speedup=ratio('wall_s'),cpu_speedup=ratio('cpu_s'),measured_quarter_s=elapsed,measured_quarter_cpu=cpu,
          archive_sha=sha(sample),source_sha=sha(P/'quarter_reference.py'),field_sha=sha(V/'scripts/field.py'),
          inputs=sha(d/'input.json'),trace_sha=sha(d/'short_fields.npz'),timing_sha=sha(d/'timings.csv'))
    save(d/'checked.json',result)
    print(plan['scenario'],passed,errs,ratio('wall_s'),ratio('cpu_s'),flush=True)
def report(done):
    out=[];proof=[]
    for k,(d,m) in done.items():
        if not k.startswith('bfit_qdct_'):continue
        z=load(d/'checked.json')
        assert sha(d/'checked.json')==m['outputs']['checked.json'] and z['inputs']==m['inputs']['input.json']
        assert sha(d/'short_fields.npz')==m['outputs']['short_fields.npz']==z['trace_sha']
        assert sha(d/'timings.csv')==m['outputs']['timings.csv']==z['timing_sha']
        assert sha(P/'quarter_reference.py')==z['source_sha'] and z['field_sha']==sha(V/'scripts/field.py')
        row=dict(id=k,scenario=z['scenario'],geometry=z['geometry'],steps=z['full']['steps'],length_mm=z['full']['length_um']*.001,
              passed=z['validation'],wall_speedup=z['wall_speedup'],cpu_speedup=z['cpu_speedup'],elapsed_quarter_s=z['measured_quarter_s'],
              **{'err_'+a:v for a,v in z['errors'].items()},evidence=(d/'checked.json').relative_to(R).as_posix(),
              origin=z['origin'],quarter_sha=z['source_sha'])
        out.append(row)
        proof.append(dict(id=k,status='PARTIALLY_VALIDATED' if z['validation'] else 'UNCONVERGED',evidence=row['evidence'],
             reason='独立标量直导双偶对称约化。与全截面 FFT 比较出口复场、功率、相位和去嵌误差。'))
    if not out:return
    table(P/'quarter_validation.csv',out);table(P/'quarter.science.csv',proof)
    expected=5
    accel=statistics.median(z['wall_speedup'] for z in out);cpu=statistics.median(z['cpu_speedup'] for z in out)
    gate=(len(out)==expected and all(z['passed'] for z in out) and accel>1.15 and cpu>1.15)
    save(P/'quarter_status.json',dict(n=len(out),expected=expected,checks_passed=all(z['passed'] for z in out),
        median_wall_speedup=accel,median_cpu_speedup=cpu,projected_pair_work_speedup=2/(1+1/accel),qualified_for_switch=gate,
        benchmark=sha(P/'quarter_validation.csv'),quarter_sha=sha(P/'quarter_reference.py')))
if __name__=='__main__':
    if '--prepare' in sys.argv:prepare()
    elif '--compare' in sys.argv:compare()
    else:
        from reduce import done
        report(done())
