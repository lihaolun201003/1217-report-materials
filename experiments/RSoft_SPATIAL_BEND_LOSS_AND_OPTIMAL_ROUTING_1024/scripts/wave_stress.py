"""Conditional, continuous full-length propagation for every frozen library entry.

Only the cross-section/material or a single uniform length scale is changed
at a time. No reselection, port motion approval or fabrication yield inference.
Compare independent spectral dimensions, homologous local perturbations, and
stationary guide symmetry before using sensitivity results.
"""
from sem_forward import ForwardSolver,CONFIGS,replace,CACHE
from sem_check import d4,guard
from sem_routes import load
from process_stress import OUTDIR,SKETCH
from common import *
from ledger import compressed
from collections import Counter,defaultdict
import gc,gzip,psutil,argparse,traceback
W=OUTDIR/'continuous'
M=CACHE/'conditional'
Q=S/'queues'/'wave_stress'
CASES=[*SKETCH,'scale_minus','scale_plus']
SCALES={'scale_minus':.999,'scale_plus':1.001}
LEVELS=['h24w','h28w']
ID='coherent_fabrication_1'
def options(level,case):
    change={dict(core='width',wave='wavelength').get(a,a):v for a,v in SKETCH.get(case,{}).items()}
    assert len(change)==(0 if case in SCALES else 1)
    return replace(CONFIGS[level],**change),SCALES.get(case,1.)

class Wave(ForwardSolver):
    def __init__(self,config,factor):
        self.common=round(1./15000/factor,16)
        self.repeated={}
        super().__init__(config,cache=False)
    def get(self,k):
        # Keep only the straight and scaled-R15 eigensystems across all routes.
        if k in self.repeated:return self.repeated[k]
        v=super().get(k)
        if k[1]==0. and k[0] in [0.,self.common]:self.repeated[k]=v
        return v

def resource(tag,done,total,starting=False):
    while True:
        cpu=psutil.cpu_percent(interval=.27)
        mem=psutil.virtual_memory().available/2**30
        disk=shutil.disk_usage(S).free/2**30
        with (Q/'resource.csv').open('a',newline='') as f:csv.writer(f).writerow([utc(),cpu,mem,disk,tag,done,total,int(starting)])
        if (Q/'stop').exists():raise InterruptedError
        if cpu<(86 if starting else 92) and mem>(1.88 if starting else 1.32) and disk>26 and not (Q/'pause').exists():break
        time.sleep(11)
    guard()

def protocol(entries):
    # Nearby rows with the same uncommon curvature are batched for matrix reuse.
    unique={}
    origin=Counter()
    for e in entries:
        h=e['seq_key']
        assert uid(e['sequence'])==h
        if h in unique:assert unique[h]['sequence']==e['sequence']
        unique[h]=e
    def rare(e):
        return tuple(sorted(set((round(max(abs(x),abs(y)),16),round(min(abs(x),abs(y)),16))
                for l,x,y in e['sequence'] if min(abs(x),abs(y))>5e-17 or (abs(x)+abs(y)>5e-17 and abs(abs(x)+abs(y)-1/15000)>1e-16))))
    return sorted(unique.values(),key=lambda e:(rare(e),e['seq_key']))

def sequence(seq,factor):
    if factor==1.:return seq
    return [[l*factor,x/factor,y/factor] for l,x,y in seq]

def compute(level,case,entries,cases,initial,all_jobs):
    cfg,factor=options(level,case)
    tag=level+'_'+case
    d=M/tag;d.mkdir(exist_ok=True,parents=True);W.mkdir(exist_ok=True,parents=True)
    plan=dict(config=cfg.slug(),factor=factor,model=ID,level=level,case=case,code=sha(__file__),
          sem=sha(Path(__file__).with_name('sem.py')),forward=sha(Path(__file__).with_name('sem_forward.py')),
          paths=uid([e['seq_key'] for e in cases]))
    chk=uid(plan)
    result={}
    if (d/'input.json').exists():assert jread(d/'input.json')==plan
    else:jwrite(d/'input.json',plan)
    groups=[cases[i:i+64] for i in range(0,len(cases),64)]
    for i,group in enumerate(groups):
        v=d/f'batch{i:03d}.json'
        if not v.exists():continue
        y=jread(v);assert y['identity']==chk and len(group)==len(y['rows'])
        for e,row in zip(group,y['rows']):
            assert row['seq_key']==e['seq_key']
            result[e['seq_key']]=row
    last=time.monotonic()
    def checkpoint():
        jwrite(Q/'checkpoint.json',dict(utc=utc(),total=all_jobs,completed=initial+len(result),active=[tag],
              within=len(result),required=len(cases),pid=os.getpid(),failed=[]))
    checkpoint()
    print(utc(),tag,len(result),'already complete',flush=True)
    if len(result)<len(cases):
        resource(tag,len(result),len(cases),True)
        s=Wave(cfg,factor)
        x=d4(s)
        a=s.run([[230000.,0.,0.]])
        assert max(abs(a[t]) for t in ['fund_db','guided_db','window_db'])<1e-6
        assert a['ref_fund']>.997 and s.info['gap_to_fourth']>0
        jwrite(d/'control.json',dict(plan=plan,guide=s.info,d4=x,straight230=a))
        cwrite(W/(tag+'_symmetry.csv'),x)
        jwrite(W/(tag+'_control.json'),dict(plan=plan,guide=s.info,straight230=a))
        for i,group in enumerate(groups):
            if group[0]['seq_key'] in result:continue
            rows=[]
            for e in group:
                if time.monotonic()-last>18.:
                    resource(tag,len(result),len(cases))
                    last=time.monotonic()
                y=s.run(sequence(e['sequence'],factor))
                assert abs(y['length_um']/1000-factor*e['length_mm'])<2e-8
                assert y['rounding_integral_rad']<1.e-9 and y['maximum_step_gain']<1e-7
                assert y['ref_fund']>.997 and all(math.isfinite(v) for v in y.values())
                rows.append(dict(seq_key=e['seq_key'],**y))
            jwrite(d/f'batch{i:03d}.json',dict(identity=chk,rows=rows),None)
            for row in rows:result[row['seq_key']]=row
            checkpoint()
            with (Q/'journal.jsonl').open('a') as f:f.write(json.dumps([utc(),tag,i,len(group),len(result)])+'\n')
            if i%12==0 or i==len(groups)-1:print(utc(),tag,len(result),len(cases),len(s.events),flush=True)
        cwrite(d/('events_'+str(time.time_ns())+'.csv'),s.events)
        del s;gc.collect()
    assert len(result)==len(cases)
    def expand():
        for e in entries:
            v=result[e['seq_key']]
            yield [e['index'],e['id'],e['route_hash'],v['seq_key'],v['length_um']*.001,
                   v['fund_db']+v['length_um']*.000005,v['guided_db']+v['length_um']*.000005,v['end_x'],v['end_y'],
                   v['ref_fund'],v['window_db'],v['maximum_step_gain'],v['rounding_integral_rad']]
    dst=W/(tag+'.csv.gz')
    compressed(dst,['index','route_id','route_hash','seq_key','length_mm','fund_total_db','guided_total_db','odd_x','odd_y','ref_fund',
           'window_excess_db','maximum_step_gain','rounding_integral_rad'],expand())
    return dict(case=case,level=level,unique=len(result),n=len(entries),plan=chk,sha256=sha(dst))

def execute():
    Q.mkdir(exist_ok=True,parents=True)
    if os.name=='nt':psutil.Process().nice(psutil.BELOW_NORMAL_PRIORITY_CLASS)
    resource('read',0,0,True)
    entries=load('LIB')
    cases=protocol(entries)
    assert len(entries)==9427 and len(cases)==9372
    jobs=[(l,r) for r in CASES for l in LEVELS]
    jwrite(Q/'plan.json',dict(jobs=jobs,seq_keys=[e['seq_key'] for e in cases]))
    rows=[]
    for j,(level,case) in enumerate(jobs):
        try:
            rows.append(compute(level,case,entries,cases,j*len(cases),len(jobs)*len(cases)))
            cwrite(W/'results.csv',rows)
        except Exception:
            jwrite(Q/f'issue_{time.time_ns()}.json',dict(tag=[level,case],when=utc(),error=traceback.format_exc()))
            raise
    t=len(jobs)*len(cases)
    jwrite(Q/'checkpoint.json',dict(utc=utc(),total=t,completed=t,active=[],failed=[]))
if __name__=='__main__':execute()

