"""Separate output mode mixing and residual escape at a remote receiving plane.

Append 6 mm of clean straight guide to the complete terminal fields. The pilot,
joint replay, full-through and PML controls quantify handoff and edge effects.
No component of incident.fld is removed. Loss changes are not additive fees.
"""
from study_jobs import *
from postbeam import valid_success,read_monitor,read_field,ME,db,powers,project
from xt_native import execute_aux
LABEL='escape'
OUT=ME/'escape'
TAIL=6000
NAMES={'V50':'V50','Z2177_637':'9d53944a25b629bbaaf6','D637':'D1da265025613fe156a93',
       'Z1778_741':'0693711f4af8acc4113c','Z1778_235':'7a6d4befd1a35f7ebd51',
       'Z1778_117':'7af77ab6cc2effea94d0','Z2177_139':'bebf02cfcb4d003fe710'}
REPEAT=['Z1778_741','Z1778_235']
def plan():
    witness,=[r for r in cread(G/'matched_endpoints.csv') if r['route_id']=='637']
    assert NAMES['D637']==witness['control_id'] and NAMES['Z2177_637']==witness['new_id']
    for label,k in list(NAMES.items())[1:]:
        if label=='D637':continue
        tag,i=label.split('_')
        assert k in [r['id'] for r in cread(G/'occurrences.csv') if r['board']==tag and r['route_id']==i]
    configs=[('Z1778_741','F','handoff')]+[(x,'F','handoff') for x in NAMES if x!='Z1778_741']
    configs+=[(x,'M','handoff') for x in [*REPEAT,'Z2177_637','V50']]
    configs+=[(x,'F',mode) for mode in ['pml','continuous'] for x in REPEAT]
    assert len(set(configs))==15
    return configs
def locate(key,t):
    a=[p for p in (S/'beam_mode'/key/t).glob('*/success.json') if key!='A' or jread(p.parent/'input.json')['settings']['length_um']>75000]
    p,=a
    return valid_success(p)
def prepare(name,tier,mode):
    k=NAMES[name];a,d,m=locate(k,tier)
    full=mode=='continuous'
    s=a['settings'];dz=s['dz'];L=s['length_um']
    assert s['pad']==24 and s['dx']==.25 and s.get('lead',100)==100 and 'bc' not in s
    raw=job(k,a['sequence']+[[TAIL,0,0]],tier)['design'] if full else job(k,[[TAIL,0,0]],tier,ref=True,options=dict(lead=0))['design']
    if not full:
        raw=raw.replace('launch_file = basis0.dat','launch_file = incident.fld\nlaunch_align_file = 0\nlaunch_tilt = 0')
        if mode=='pml':raw=raw.replace('bc_type = BC_STBC','bc_type = BC_PML\npml_width_x = 5.0\npml_width_y = 5.0')
        assert 'launch_file = incident.fld' in raw
    label=name+'_'+tier+'_'+mode
    meta=dict(name=name,id=k,grid=tier,mode=mode,length_um=TAIL+(L if full else 0.),
         original_monitor=m['outputs']['out.mon'],parent_field=m['outputs']['out.fld'],dx=s['dx'],dz=dz,pad=s['pad'],
         parent=d.relative_to(S).as_posix(),added_um=TAIL,lead=100)
    return label,raw.encode('ascii'),meta,a
def locked(cases):
    spec=[dict(id=k,design=sha(d),data=m) for k,d,m,_ in cases]
    path=OUT/'protocol.json'
    if not path.exists():
        assert not any((S/LABEL).glob('*/*/attempt-*/execution.json'))
        jwrite(path,dict(utc=utc(),purpose='Check clean-guide relaxation and terminal field handoff. Chosen after M,F. No bend fit.',cases=spec))
    assert jread(path)['cases']==spec
    print('registered',len(cases),uid(spec),flush=True)
def process(case,run):
    label,raw,u,a=case
    d=S/u['parent']
    full=u['mode']=='continuous'
    if run:
        p,m=execute_aux(label,raw,u,label=LABEL,args=[f"monitor_step_size={u['dz']}"],auxiliary=None if full else {'incident.fld':d/'out.fld'})
    else:
        valid=[f for f in (S/LABEL/label).glob('*/attempt-*/execution.json') if (e:=jread(f))['success'] and e['data']==u and e['design_sha256']==sha(raw)]
        if not valid:return
        p=valid[-1].parent;m=jread(valid[-1])
    assert m['success'] and m['design_sha256']==sha(raw) and all(m['outputs'][f]==sha(p/f) for f in ['out.mon','out.fld','design.ind'])
    if not full:assert sha(p/'incident.fld')==sha(d/'out.fld')==u['parent_field']
    if u['mode']=='pml':
        import re
        s=(p/'log.txt').read_text(errors='replace')
        k=re.findall(r'NX=(\d+),? NY=(\d+)',s)
        assert len(k)==2 and all(int(k[1][i])-int(k[0][i])==40 for i in range(2)),k
    (OUT/(label+'.ind')).write_bytes(raw)
    _,dr,mr=locate('A',u['grid'])
    assert mr['basis_sha256']==m['basis_sha256'] and mr['solver_sha256']==m['solver_sha256']
    obs=read_monitor(p);old=read_monitor(d);flat=read_monitor(dr)
    last=old[-1]
    if full:
        assert np.array_equal(obs[:len(old),0],old[:,0])
        prior=np.max(abs(old[:,1:5]-obs[:len(old),1:5]))
        cut=obs[len(old)-1:].copy()
        assert prior<2.e-5,prior
        cut[:,0]-=last[0]
    else:
        prior=None
        cut=obs.copy()
    assert cut[0,0]==0. and abs(cut[-1,0]-TAIL)<=u['dz']+.01
    idx=np.searchsorted(flat[:,0],cut[:,0]+last[0])
    assert np.array_equal(flat[idx,0],cut[:,0]+last[0])
    scale=1. if full else last[2]/cut[0,2]
    data=scale*powers(cut)
    loss=db(data,powers(flat[idx]))
    parent=db(powers(old[-1:])[0],powers(flat[idx[0]:idx[0]+1])[0])
    rem=data[:,2]-data[:,1]
    assert np.min(rem)>-.0005
    end=project(p/'out.fld')
    reproject=db([end['file_fund'],end['file_guided'],end['file_window']],powers(cut)[-1])
    f=OUT/(label+'.npz')
    # Raw powers and phases. No fitted modal state enters the launch.
    np.savez_compressed(f,monitor=cut,straight=flat[idx],parent=last,scale=scale)
    v=dict(**u,prefix_abs_diff=prior,scale=scale,actual_start_um=last[0],samples=len(cut),path=p.relative_to(S).as_posix(),
        monitor_sha=m['outputs']['out.mon'],field_sha=m['outputs']['out.fld'],flat_sha=mr['outputs']['out.mon'],
        norm_start=cut[0,2],min_R=min(rem),max_window=max(data[:,2]),end_R=rem[-1],start_R=rem[0],
        residual_change=rem[-1]-rem[0],window_escape=data[0,2]-data[-1,2],guided_decrease=data[0,1]-data[-1,1],
        within_last_mm_R_min=min(rem[cut[:,0]>=TAIL-1000]),within_last_mm_R_max=max(rem[cut[:,0]>=TAIL-1000]))
    assert abs(v['window_escape']+v['residual_change']-v['guided_decrease'])<1.e-10
    for i,k in enumerate(['fund','guided','window']):
        v[k+'_original_db']=parent[i];v[k+'_seam_db']=loss[0,i]-parent[i]
        v[k+'_post_db']=loss[-1,i];v[k+'_change_db']=loss[-1,i]-loss[0,i]
        v[k+'_span_db']=np.ptp(loss[:,i]);v[k+'_last_mm_db']=np.ptp(loss[cut[:,0]>=TAIL-1000,i])
        v[k+'_reprojection_shape_db']=reproject[i]-reproject[2]
    # Track odd-channel complex coherence up to a global phase.
    def transform(row):
        return np.sqrt(row[[1,3,4]]/row[2])*np.exp(1j*np.deg2rad(row[5:]-row[5]))
    err=transform(last)-transform(cut[0])
    v['seam_max_complex_error']=max(abs(err))
    print(utc(),label,*(f"{v[k]:.6g}" for k in ['start_R','end_R','window_escape','guided_change_db','guided_seam_db','seam_max_complex_error']),flush=True)
    read_monitor.cache_clear()
    return v
def main(run,pilot,final):
    OUT.mkdir(exist_ok=True,parents=True)
    jobs=[prepare(*q) for q in plan()]
    locked(jobs)
    if run:
        q=S/'queues'/LABEL;q.mkdir(exist_ok=True,parents=True)
        if not (q/'limit.txt').exists():(q/'limit.txt').write_text('15')
    rows=[]
    for case in jobs[:1] if pilot else jobs:
        r=process(case,run)
        if r:rows.append(r);cwrite(OUT/'trials.csv',rows)
    if not final:return
    assert len(rows)==15
    by={(r['name'],r['grid'],r['mode']):r for r in rows}
    checks=[]
    for name in NAMES:
        g=by[name,'F','handoff']
        for grid,mode in [('M','handoff'),('F','pml'),('F','continuous')]:
            x=by.get((name,grid,mode))
            if x is None:continue
            obs=dict(name=name,tier=grid,mode=mode,end_residual_difference=x['end_R']-g['end_R'],
                escape_delta=x['window_escape']-g['window_escape'])
            for s in ('fund','guided','window'):
                for p in ['post','change']:
                    attr=s+'_'+p+'_db'
                    obs['delta_'+attr]=x[attr]-g[attr]
            checks.append(obs)
    assert len(checks)==8
    cwrite(OUT/'sensitivity.csv',checks)
if __name__=='__main__':main('--run' in sys.argv,'--pilot' in sys.argv,'--final' in sys.argv)

