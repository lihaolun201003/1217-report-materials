"""Matched scalar monitor measurements. Columns 1,3,4 are the driven arm templates.
Columns 5-7 and 8-10 are spatially meaningful only if the ports are separated and in the window.
"""
from p8_common import *
def db(a,b=1.):
    return 10*math.log10(a/b) if a>0 and b>0 else math.nan
def monitor(path):
    with Path(path).open('rt',encoding='ascii') as f:
        hd=[next(f).strip().split(':',1)[1].strip().split() for _ in range(5)]
        assert hd[2][:4]==['FILE_POWER','TOTAL_POWER','FILE_POWER','FILE_POWER']
        assert hd[1][:4]==['1','0','1','1']
        a=[tuple(map(float,s.split())) for s in f if s.strip()]
    assert all(len(r)==len(hd[0])+1 and all(math.isfinite(v) and v>=0 for v in r) for r in a)
    assert a[0][0]==0 and all(a[i+1][0]>a[i][0] for i in range(len(a)-1))
    return a
def case_values(r):
    m=dict(fund=r[1],window=r[2],xodd=r[3],yodd=r[4],guided=r[1]+r[3]+r[4])
    if len(r)>=8:m.update(neighbor_fund=r[5],neighbor_odd_x=r[6],neighbor_odd_y=r[7],neighbor_guided=sum(r[5:8]))
    if len(r)>=11:m.update(neighbor2_fund=r[8],neighbor2_odd_x=r[9],neighbor2_odd_y=r[10],neighbor2_guided=sum(r[8:11]))
    return m
def contrast(active,reference,tail=10.):
    assert [r[0] for r in active]==[r[0] for r in reference]
    x0=case_values(active[0]);y0=case_values(reference[0])
    x=case_values(active[-1]);y=case_values(reference[-1])
    out=dict(n_samples=len(active),z_um=active[-1][0],input_fund=x0['fund'],ref_input_fund=y0['fund'],
       input_total=x0['window'],ref_input_total=y0['window'],input_guided=x0['guided'],ref_input_guided=y0['guided'],
       max_window_power=max(r[2] for r in active),ref_max_window_power=max(r[2] for r in reference))
    for k,v in x.items():out.update({k:v,'ref_'+k:y.get(k)})
    for scope in ('fund','guided','window'):
        v=[-db(case_values(a)[scope]/x0['window'],case_values(b)[scope]/y0['window']) for a,b in zip(active,reference)
           if a[0]>=active[-1][0]-tail-1e-7]
        out.update({scope+'_db':v[-1],scope+'_span_db':max(v)-min(v),scope+'_min_db':min(v),scope+'_max_db':max(v)})
    out.update(launch_ok=min(x0['guided'],y0['guided'])>.997 and abs(x0['window']-1.)<1e-4 and abs(y0['window']-1.)<1e-4,
       fund_port_stable=out['fund_span_db']<=.005,guided_port_stable=out['guided_span_db']<=.005)
    for k in ['neighbor_fund','neighbor_guided','neighbor2_fund','neighbor2_guided']:
        if k not in x or k not in y:continue
        signal=db(x[k],x0['window']);noise=db(y[k],y0['window'])
        margin=signal-noise
        out.update({k+'_raw_db':signal if math.isfinite(signal) else None,k+'_background_db':noise if math.isfinite(noise) else None,
                    k+'_margin_db':margin if math.isfinite(margin) else None,k+'_above_floor':math.isfinite(margin) and margin>=10})
    return out
def readnew(name):
    wd=JOBS/name; task=jread(wd/'task.json');spec=jread(wd/'experiment.json')
    assert task['state']=='COMPLETED' and task['rc']==0 and not task['missing']
    assert all(task['inputs'][k]==v for k,v in spec['inputs'].items())
    assert [str(a).lower() for a in task['cmd'][1:]]==[str(a).lower() for a in spec['arguments']]
    assert sha(wd/'out.mon')==task['outputs']['out.mon']
    return monitor(wd/'out.mon'),spec,task

