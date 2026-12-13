"""Second-stage local refinement around large F excess and neighboring valleys.

Use the signed physical three-dimensional centreline for every test. Independent
scalar solutions select new native checks. They are excluded from model training.
"""
from common import *
from sweep import SW,design,devices
from postbeam import NR
from collections import defaultdict,Counter
import argparse
P=SW/'refinement_2'
ORIGINAL=devices()
def fit_conditions(r):
    q=r['stats']
    if r['family']=='E':
        grammar=r['stub_mm']>1.e-7 and q['n_arcs']==2
        dmid=None
    else:
        dmid=abs(r['analytic'][-3]['q'][2]-r['analytic'][2]['p'][2])*1000
        grammar=(abs(r['R']-15)<1.e-7 and dmid>=max(50,abs(q['dz_um'])*.25)-.0001 and abs(r['mid_slope'])>=.0005-1.e-7)
    grid=abs(q['dz_um']/50-round(q['dz_um']/50))<1.e-7 and .1<abs(q['dz_um'])<=450.00001
    return dict(delta_compatible_50=grid,central_dz_um=dmid,shape_rule=grammar,meets_local_router_conditions=grammar and grid,
                isolated_pose_only=True,no_clearance_claim=True)
def generate():
    rows=[];prior={}
    for key,r in ORIGINAL.items():
        a,b,c=r['theta'],r['height'],r['R']
        if r['family']=='F' and r['run_mm']==2 and r['peak_to_through_angle_ratio']==4:
            prior[a,b,c]=key
        rows.append(dict(id=key,pair=r['pair'],family=r['family'],theta_deg=a,height_um=b,R_mm=c,**fit_conditions(r)))
    cwrite(SW/'controlled_domain.csv',rows)
    for q in ['E','F']:
        print(q,'50um-compatible and meeting local rule',sum(int(x['meets_local_router_conditions']) for x in rows if x['family']==q))
    db={}
    scans=[('theta50',np.arange(22.5,37.501,.125),[50.]),('height30',[30.],np.arange(50,150.01,2.5)),
           ('height60',[60.],np.arange(50,150.01,2.5)),('theta100',np.arange(55.,65.001,.125),[100.])]
    flags=defaultdict(list)
    for axis,angles,heights in scans:
        for t in angles:
            for h in heights:flags[float(t),float(h)].append(axis)
    for (t,h),groups in flags.items():
        old=prior.get((t,h,15))
        key=old or ('peak_'+uid([t,h])[:15])
        r=ORIGINAL[key] if old else design(t,h,15.,'F')
        assert r['stub_mm']==0
        assert r['R']>=15 and r['stats']['travel_um']<=450.00001 and len(r['analytic'])==7
        db[key]=dict(groups=groups,reused=old is not None,**fit_conditions(r),**r)
    jwrite(P/'geometries.json',db,None)
    print('F cases',len(db),sum(q['reused'] for q in db.values()),'reuse',flush=True)
    return db
def panels(db,labels):
    from sem_check import CONFIGS,encode,guard,Solver,CACHE
    for label in labels:
        cfg=CONFIGS[label];state=encode(cfg)
        proof=jread(CACHE/'controls'/(label+'.json'))
        assert proof['identity']==state and all(r['passed_reference'] for r in proof['records'])
        guard();solver=Solver(cfg,cache=True,save_min=1)
        assert abs(solver.info['beat_um']-proof['guide']['beat_um'])<1.e-7
        out=[];q=S/'queues'/('peak_'+label);q.mkdir(parents=True,exist_ok=True);start=time.monotonic()
        for key,d in db.items():
            guard()
            if (q/'stop').exists():raise InterruptedError
            seq=d['sequence'];identifier=uid([seq,state])
            f=CACHE/'controlled'/label/(identifier[:24]+'.json')
            if not f.exists():
                assert not d['reused'],(key,'collect controlled_D before running peak.py')
                a=solver.run(seq,detail=False)
                jwrite(f,dict(id=identifier,info=a,when=utc()),None)
            a=jread(f);assert a['id']==identifier
            v=a['info']
            assert abs(v['length_um']-1000*d['stats']['length_mm'])<1.e-5 and v['maximum_step_gain']<1.e-7
            angled=seq[3][0]
            out.append(dict(id=key,groups='|'.join(d['groups']),reused=d['reused'],theta_deg=d['theta'],height_um=d['height'],
                R_mm=d['R'],length_mm=d['stats']['length_mm'],central_arc_um=angled,beat_um=solver.info['beat_um'],span_beats=angled/solver.info['beat_um'],
                meets_local_router_conditions=d['meets_local_router_conditions'],model=label,
                **{k:v[k] for k in ['fund_db','guided_db','window_db','fund','guided','window','end_x','end_y','ref_fund','ref_guided']},
                conversion_db=v['fund_db']-v['guided_db'],sample_sha=sha(f),identity=identifier))
            if len(out)%10==0 or len(out)==len(db):
                print(utc(),label,len(out),'/',len(db),round(time.monotonic()-start,2),flush=True)
                jwrite(q/'checkpoint.json',dict(completed=len(out),total=len(db),failed=[],active=[] if len(out)==len(db) else [key],utc=utc()))
                cwrite(P/(label+'.csv'),out)
        del solver
def choose(db):
    from study_jobs import job
    source=cread(P/'h28w.csv')
    assert len(source)==len(db)
    names=set();fine=set();choices=[];features=[]
    for axis in sorted({a for r in db.values() for a in r['groups']}):
        key='theta_deg' if axis.startswith('theta') else 'height_um'
        t=sorted((r for r in source if axis in r['groups'].split('|')),key=lambda r:float(r[key]))
        x=np.array([float(r[key]) for r in t]);v=np.array([float(r['fund_db']) for r in t])
        assert np.allclose(np.diff(x),x[1]-x[0])
        peaks=np.flatnonzero((v[1:-1]>v[:-2])&(v[1:-1]>v[2:]))+1
        valleys=np.flatnonzero((v[1:-1]<v[:-2])&(v[1:-1]<v[2:]))+1
        old=[float(r['fund_db']) for r in t if r['reused']=='True']
        # Interval of the steepest change on the actual fine scan, no interpolated extrema.
        j=int(np.argmax(abs(np.diff(v))))
        for why,i in [('max',np.argmax(v)),('min',np.argmin(v)),('steep_A',j),('steep_B',j+1)]:
            h=t[i]['id'];old_point=db[h]['reused']
            names.add(h)
            if why in ('max','min'):fine.add(h)
            choices.append(dict(id=h,selection='h28w',axis=axis,reason=why,x=x[i],fund_db=v[i],coordinate=key,original_case=old_point))
        features.append(dict(axis=axis,coordinate=key,low=x[0],high=x[-1],step=x[1]-x[0],n=len(v),
              min_db=min(v),min_at=x[np.argmin(v)],max_db=max(v),max_at=x[np.argmax(v)],
              original_min_db=min(old),original_max_db=max(old),max_adjacent_step_db=abs(v[j+1]-v[j]),
              n_peaks=len(peaks),n_valleys=len(valleys),median_peak_spacing=np.median(np.diff(x[peaks])) if len(peaks)>1 else None))
    cwrite(P/'triggers.csv',choices);cwrite(P/'extrema.csv',features)
    from controlled_D import jobs
    from study_jobs import sequence_batch
    f0={a['name'] for a in sequence_batch('sweepF') if not a['ref']}
    # Deliberately include the initiating point and a case on the 50-um height grid.
    main={k for k,d in db.items() if (d['theta'],d['height']) in [(30,50),(60,100)]}
    fine.update(main)
    tasks=[]
    for h in sorted(names|main):
        seq=db[h]['sequence']
        if not db[h]['reused']:tasks.append(job(h,seq,'M',kind='peak'))
        if h in fine and h not in f0:tasks.append(job(h,seq,'F',kind='peak'))
        if h in main:tasks.append(job(h,seq,'U',kind='peak'))
    print('targets',Counter(t['tier'] for t in tasks),'equivalent mm',round(sum(r['settings']['length_um']/r['settings']['dz']*(.25/r['settings']['dx']*r['settings']['pad']/24)**2 for r in tasks)/1.e3),flush=True)
    cwrite(P/'native_plan.csv',[dict(id=h,source='prior' if db[h]['reused'] else 'new',theta_deg=db[h]['theta'],height_um=db[h]['height'],
          check_M=True,check_F=h in fine or h in f0,check_U=h in main) for h in sorted(names|main)])
    return tasks
def collect(db):
    bp={(z['id'],z['tier']):z for z in cread(NR/'beam_pairs.csv')}
    panels={m:{z['id']:z for z in cread(P/(m+'.csv'))} for m in ('h28w','s28w')}
    results=[]
    for spec in cread(P/'native_plan.csv'):
        h=spec['id'];s=db[h]
        for tier,test in [('M',['M','sweep','adaptive']),('F',['F','sweepF']),('U',['U'])]:
            if spec['check_'+tier]!='True':continue
            z,=[bp[h,t] for t in test if (h,t) in bp]
            assert float(z['input_fund'])>.9999
            for sc in ['fund','guided']:
                n=float(z[sc+'_db']);x=float(panels['s28w'][h][sc+'_db']);y=float(panels['h28w'][h][sc+'_db'])
                results.append(dict(id=h,theta_deg=s['theta'],height_um=s['height'],tier=tier,scope=sc,
                      local_rule_compatible=s['meets_local_router_conditions'],bp_db=n,s28w_db=x,h28w_db=y,
                      delta_s28w_db=x-n,delta_h28w_db=y-n,output_odd=float(z['end_oddX'])+float(z['end_oddY']),
                      window_db=z['window_db'],monitor_sha=z['monitor_sha256']))
    cwrite(P/'native_checks.csv',results)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for k in ('generate','select','native','collect'):p.add_argument('--'+k,action='store_true')
    p.add_argument('--panels',nargs='+')
    a=p.parse_args()
    db=generate() if a.generate else jread(P/'geometries.json')
    if a.panels:panels(db,a.panels)
    if a.select or a.native:
        todo=choose(db)
        if a.native:
            from native_controls import serial
            serial(todo,'peak_checks',slot=5,solver_cap=12)
    if a.collect:collect(db)
